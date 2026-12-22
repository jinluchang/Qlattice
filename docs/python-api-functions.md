# Qlattice Python API: Functions and Classes

This document is a single-file inventory of the public Python interface of the three core Qlattice packages — `qlat_utils`, `qlat`, and `qlat_ref` — as installed together in the Qlattice 1.22 environment. It records public functions with their signatures, public classes with constructors, bases, public attributes and public methods, and the curated non-callable public data/configuration names. Everything is grouped by package and logical domain (not declaration order), so the document reads as one cohesive reference rather than three concatenated lists.

(about)=
## About this inventory

(about-purpose)=
### Purpose and scope

This reference is for users of the installed packages and for maintainers who need a complete, navigable map of what is public. It covers the installed public Python surface of `qlat_utils`, `qlat`, and `qlat_ref`: module-level public functions, public classes, public class methods, and curated non-callable public data/configuration names, including module-only public APIs. It does not document internal helpers, C++/Cython implementation details, CLI tools, or the separate `qlat_gpt`, `qlat_grid`, and `qlat_cps` surfaces; see [Scope notes and exclusions](#scope-notes).

(about-basis)=
### Extraction basis

- **Packages:** `qlat_utils`, `qlat`, and `qlat_ref`, each version `1.22`, from the workspace sources (Python 3.14.10). The `qlat_utils` and `qlat` Python API entries were refreshed for the task-262 generic Python/Cython field-handle fixes and box-`Both` default pass: generic top-level `Field`/`SelectedField`/`SelectedPoints` classes (with their `FieldBase`/`SelectedFieldBase`/`SelectedPointsBase` bases and domain alias subclasses), extended 15-value `DataType`, eight-field `DataView`, coordinate containers, restored `to_numpy`/`from_numpy` and `init_from_sp_ssp`/`init_from_sf_ssp` APIs, and empty legacy `field_type_dict` registries (no generated concrete classes). For this pass, current evidence for the CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both and `IsBasicFieldType<uint8_t>` removal pass is the compressed-eigen Char build: the final default build (`tmp/task-uint8-default5.log`, exit 0, 11 builds, docs derivation included) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.58 s and links result `/nix/store/ibyfnjjlqgnb6spzy3p7537gld68zgqs-qlat-jhub-env`; qlat-utils is cached there from the passing `tmp/task-uint8-default3.log` check **694 passed, 3083 subtests** in 9.41 s, and the direct final-env run (`tmp/task-uint8-qlat-utils-final.log`) reports **694 passed** in 8.86 s (no subtest count in the direct environment). The `IsBasicFieldType<uint8_t>` compatibility specialization is removed and `IsBasicDataType<uint8_t>` is retained for raw bytes; `CompressedEigenSystemData` now derives from `FieldT<Char>`, with the four compressed-eigen byte I/O boundaries in `commpressed-eigen-io.cpp` using `Vector<Char>`/`ConstVector<Char>` and `uint8_t` views. The updated guards assert `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`; `test_lat_data_compat.py` data-type header compatibility counts are now 9 `value=true` and 5 `is_complex=false` (10->9, 6->5) with `assertNotIn("struct IsBasicFieldType<uint8_t>", dtype_header)`, and `test_lat_data.py` updates its `is_complex=false` count 6->5 plus the same assertNotIn (no new tests/examples; test counts are unchanged). The targeted `CompressedEigenSystemData` probe compiles and runs clean (`tmp/task-uint8-compressed-probe-compile-final.log`, `tmp/task-uint8-compressed-probe-run-final.log`, CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`), exercising init, `get_elem` byte alias, all four adapted boundaries and the trait checks. No CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the source state's final lint and diff checks are clean (`tmp/task-uint8-lint-final.log`: `No changes needed.`; `tmp/task-uint8-diffcheck-final.log`); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. Test details: qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new test) and qlat-utils remains **694 tests / 3083 subtests** (22 modules). The uint8_t-removal guards in `test_data_view_error_taxonomy.cpp` (new static_assert) and `test_lat_data_compat.py`/`test_lat_data.py` (header `value=true` 10->9, `is_complex=false` 6->5, and `assertNotIn` for the removed field trait; `test_lat_data.py` also has lint normalization only) pass; existing test details: qlat-utils `TestExtendedDataTypeClass` (2 tests: `test_extended_members_and_derived_metadata`, `test_extended_aliases_and_latdata_rejection`); qlat `test_ref_parity.py` has 46 tests including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` (2 subtests for spatial/time smearing); `TestCoordinateContainers` (4 tests: `test_elemtype_metadata_and_type_classes`, `test_generic_dtype_forms_and_removed_factory_names`, `test_coordinate_field_buffers_copy_and_assign`, `test_coordinate_selected_field_and_points_buffers`), `TestGenericFieldCythonGuards` (2 tests: `test_no_templated_cython_field_declarations`, `test_field_handles_are_generic_non_template_classes`), `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py`'s `test_copy_without_data_allocates_fresh_metadata_preserving_objects` and C++ `test_geometry_box_both_lifecycle` harness, and `TestGlbSumLatData.test_glb_sum_method_preserves_source` (all six dtypes, 1 and 2 ranks) with the extended `test_glb_sum_copy_all_dtypes_and_shapes` source-preservation assertion after `q.glb_sum` dispatch. The C++ `examples-cpp/lat-data` probe continues to verify shared copy construction and independent deep assignment. Previous evidence is historical: the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `tmp/task202f-smear-fix-cuda1.log`, `tmp/task202f-smear-fix-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes (`tmp/task202f-smear-fixed-default.log`, `-cuda.log`, `-cudasupport.log`, checkdiff files 0 bytes), 2-rank `prop-smear`/`smear-api` passes (`tmp/task202f-prop-smear-{cuda,cudasupport}.log`, `tmp/task202f-smear-api-{cuda,cudasupport}.log`) and the new `TestSmearParity` pre-fix CUDA/cudasupport failures (`tmp/task202f-newtest-prefix-{cuda,cudasupport}.log`) vs post-fix 1/2-rank passes (`tmp/task202f-newtest-default.log`, `tmp/task202f-newtest-2rank-{default,cuda,cudasupport}.log`); the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with its 2-rank targeted `glb_sum` 11 passed/55 deselected, full 2-rank `test_lat_data.py` 66 passed per rank and 2-rank `docs-lat_data.py`/`lat-data-mpi-collectives.py` passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14 s / 38.02 s, qlat 193+2 skipped/584 in 7.75 s / 22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10 evidence (`tmp/build-current10.log`: qlat-utils 694/3083 in 9.81 s; qlat 192 passed, 2 skipped, 584 subtests in 7.72 s) and build20 evidence (`tmp/field-generic-build20.log`: qlat-utils 694/3083 in 9.14 s; qlat 188+2 skipped/572 in 6.97 s; docs derivation failed on stale concrete-class autosummary) are historical. The previous task-262 Memory ownership refactor and non-plain vector fix Nix install checks reported **692 tests / 3061 subtests** (8.87 s default, 38.85 s CUDA, 38.99 s cudasupport; 0 skipped). Its direct one-rank suite reported **692 passed** (11.92 s default, 33.85 s CUDA, 33.79 s cudasupport; no subtest count in that direct environment). The full two-rank suite was not rerun; the last default two-rank check ran only `tests/test_mpi.py` and reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was not rerun for this refactor (**gate held**); `lint.py --check` and `git diff --check` were not rerun for this docs-only pass. The C++ `dist-io` and `selected-field` examples passed in default, CUDA and cudasupport (exit 0). The previous task-262 external-memory and remaining view-API cleanup Nix install checks reported **692 tests / 3061 subtests** (8.92 s default, 36.62 s CUDA, 36.53 s cudasupport; 0 skipped), its direct one-rank suite **692 passed, 3073 subtests** (8.71 s default, 8.57 s CUDA, 8.57 s cudasupport), and its gate **400.9 s** (all 14 builds). The previous task-262 API/static audit and MemoryView/view/geometry cleanup Nix checks reported 692/3061 (8.86 s default, 37.35 s CUDA, 37.38 s cudasupport), its direct one-rank suite reported 692 passed (9.60/34.38/34.19 s; no subtest count in that direct environment), and its gate finished in 404.3 s. Historical task-262 memory-device Nix checks were 691/3061 (8.89 s default, 38.34 s CUDA, 37.13 s cudasupport) and its direct one-rank suite 691/3073 (9.29/34.58/35.65 s), with the earlier two-rank run 184 passed, 566 subtests per rank (default 13.31/13.14 s; CUDA 23.89/23.91 s). Historical task-262 inline-policy Nix checks were 690/3050 (7.78 s default, 31.33 s CUDA, 31.43 s cudasupport), its direct one-rank suite was not rerun, and the earlier task-262 public-surface direct run reported 690 passed in 7.36 s (no subtest count in that direct environment; task-245 7.24/26.26 s; task-242 default 7.39 s). For the previous task-262 Memory ownership refactor and non-plain vector fix, qlat Nix checks reported **184 passed, 2 skipped, 564 subtests** (7.07 s default, 21.62 s CUDA, 21.55 s cudasupport), the two skips being the sibling-tree static guards absent from a qlat-only build. Its direct one-rank suite reported **186 passed** (9.41 s default, 20.36 s CUDA, 20.91 s cudasupport; no subtest count in that direct environment). The full two-rank suite was not rerun; the last default two-rank check ran `tests/test_mpi.py` only and reported **32 passed per rank** (0.35/0.34 s). The full `--group tests` gate was not rerun for this refactor (**gate held**); `lint.py --check` and `git diff --check` were not rerun for this docs-only pass. The C++ `dist-io` and `selected-field` examples passed in default, CUDA and cudasupport (exit 0). The previous task-262 external-memory and remaining view-API cleanup Nix checks were **184 passed, 2 skipped, 564 subtests** (7.16/21.99/21.94 s), its direct suite **186 passed, 564 subtests** (7.84/7.87/7.88 s), and its gate **400.9 s** (all 14 builds). The previous task-262 API/static audit and MemoryView/view/geometry cleanup Nix checks were 183 passed, 2 skipped, 564 subtests (7.13 s default, 21.90 s CUDA, 22.00 s cudasupport), its direct one-rank suite 185 passed (7.88/20.19/20.75 s), and its gate 404.3 s. Historical memory-device Nix checks were 182 passed, 2 skipped, 564 subtests (7.07 s default, 21.76 s CUDA, 21.80 s cudasupport), its direct suite 184/564 (7.79/20.57/22.70 s), and its earlier two-rank run 184 passed, 566 subtests per rank. Historical inline-policy Nix checks were 182+2 skipped/564 (7.12 s default, 22.67 s CUDA, 22.77 s cudasupport), with its earlier public-surface direct run 184/7.74 s (task-245 8.00/22.02 s); the two skipped static guards reference sibling qlat-utils/examples-py trees absent from the qlat-only build. A task-243 two-rank run before the 10 geometry tests passed 174 per rank (0 skipped; 4.69 s and 4.67 s; no pytest-subtests counts in that environment).

    The installed `memory.h` (162 lines) and the installed internal `memory-device.h` (146 lines, listed next to `memory.h` in `qlat-utils/qlat_utils/include/qlat-utils/meson.build`) split declarations from device definitions: `memory.h` includes `<qlat-utils/memory-device.h>` at the end, `memory-device.h` includes `memory.h`, both include orders are self-contained, and no non-installed header is included by an installed header. `memory.h` exposes `MemoryView`, MemType/alignment helpers, alloc/free/copy/set, `get_copy_exec_mem_type`, `sync_after_write`, cache-clear and malloc-stat declarations; `Memory`, `MemoryStats`/`MemCache`, tuning helpers, `alloc_mem_alloc`/`free_mem_free`, `MemoryViewMap`/`get_memory_view_map`, the host bank and `memory_view_*` helpers are in non-installed `qlat-utils/qlat_utils/lib/memory-internal.h`. `everything.pxd` no longer declares the `Memory` cppclass and keeps only the minimal `memory.h` extern block; Cython/PXD and installed headers use public `MemoryView` methods (the old `get_memory()` methods are removed). `Memory` is internal (40 bytes CPU-only / 48 bytes CUDA/HIP with `alignof(Memory) == 8`; public fields `p`, conditional `p_acc`, `Long size`, `mutable MemType mem_type`, `Int alignment = 1`, `bool is_external_memory = false`, then the private non-negative `Long ref_count`; default empty constructor (`ref_count=0`); explicit owned constructor `Memory(Long size, MemType, Long alignment=1)` allocating/owning storage (`ref_count=1`; dual Both Cpu+Acc with partial-failure cleanup; zero size is an owned zero-size typed slot); explicit-pointer constructor `Memory(void* p, void* p_acc, Long size, MemType, Long alignment=1)` always external and never allocating/freeing (`ref_count=1`); copy construction/assignment deleted; noexcept move construction/assignment transferring and resetting the source; `swap`, `clear`, `reset`, `clear_storage(target)`; destructor; public refcount mutators `add_ref`/`increase_ref_count`/`release_ref`/`decrease_ref_count`; `get_ref_count()`, `get_p()`, `get_p_acc()`, `get_size()`, `get_mem_type()`, `get_alignment()`, `data_size()`, `is_owned()`, `is_external()`, `is_empty()`, `set_zero()`, `copy_from()`, `sync_to_acc()`, `sync_to_cpu()`, `check_sync_range()`; private storage-only friend `Memory::set_mem_type`; `alloc_mem`/`free_mem` called only by `Memory` and tests). All `set_view*`/`adopt_borrowed`/`is_view`/`is_borrowed` names are removed; `MemoryView` has the host factory `adopt_owned(Long size, MemType, Long alignment=1)`, the new public static `adopt_external(p, p_acc, size, mem_type, alignment)`, `is_slot_external()`, `set_mem_type`/`set_slot_mem_type` (the sole public bank/type-change entry, validating registration/refcount, synchronizing, calling the private friend, refreshing `p`/`p_acc` for all registered handles and revalidating; the old `memory_bank_set_mem_type` is removed), and `memory_view_find_bank_slot(p, size, mem_type, alignment)` (declared in `memory-device.h`, defined out-of-line in `lib/vector.cpp`; matches pointer/size/mem_type/valid alignment, prefers owned over external, errors on metadata mismatch or absent pointer). `vector`/`box` share `MemoryView` on copy construction, moves transfer and empty the source, copy assignment is deep, and `vector_share_cast` provides cheap byte-cast sharing for `as_type`/selected-field projections; `set_mem_type` allows shared owned slots in place and rejects external slots (no detach path). For non-plain `vectorGeneric` elements, `set_mem_type` calls `relocate_non_plain_elements`: temporary CPU copies, destroy old, `MemoryView::set_mem_type`, placement-construct target, and failure cleanup/restore (a restore failure calls `std::terminate`); non-plain `boxGeneric` has no element-lifetime support (raw `copy_mem`; unsupported and not lifetime-safe — use `vectorGeneric`). `Field`/`SelectedField`/`SelectedPoints` default copy constructors cheaply share; copy assignment is deep/fresh; `set_field_from_pointer` has no `is_copy` and shares an existing bank slot (fresh geometry); `FieldG`/`SelectedFieldG` owned `field_gpu` paths allocate fresh owned `MemoryView` storage with `adopt_owned(size, target, alignof(M))`, set the base `Field::n`, copy the legacy `field_gpu` data in, release the legacy `vector_gpu` buffer through its original path, and leave `field_gpu` a non-owning alias (`is_copy=true`), while raw-pointer/`vector_gpu` overloads alias external storage via `adopt_external` and preserve in-place writeback (external aliases do not keep the source alive). Python `copy(is_copying_data=True)` deep-copies; `copy(is_copying_data=False)` now allocates fresh zeroed data (and independent `fsel`/`psel` metadata for selected containers), matching the current typed/generic copy semantics. The task-262 API/static policy leaves no `API inline`/`API static` function bodies in installed headers (the 85 `API inline` removal and guard details are in the core docs).

  The public layouts measured in the previous Memory ownership pass remain CPU-only `MemoryView` 16, `vector` 24, `box` 16 and CUDA/HIP `MemoryView` 24, `vector` 32, `box` 24; that pass also measured the then-typed container layouts `Field`/`SelectedField`/`FieldSelection` 56/64/168 CPU-only and 72/80/216 CUDA/HIP. For the current task-262 large FieldT/type-erasure refactor, the typed containers are `FieldT`/`SelectedFieldT`/`SelectedPointsT` and bare `Field`/`SelectedField`/`SelectedPoints` are type-erased handles; the generic-handle layout was not re-measured by this docs-only pass. This is an internal/ABI change that does not change the Python API; `MemoryAcc` and the mirror are removed. The Python tests include the qlat-utils `MemoryView`/`vector`/`box` public-API contract and public layouts, external-memory adoption and bank-slot sharing (`test_external_memory`), standalone `memory.h` and `memory-device.h` compile probes (`test_memory_header_self_contained` and `test_memory_device_header_self_contained`), a public-surface token/inline-policy guard over both headers (no inline function definitions or `API inline`; declarations/definitions split; `API` declarations for the moved functions; `qacc` allowlist declared in `memory.h` and defined in `memory-device.h`; requires `adopt_external`/`is_slot_external`/`memory_view_find_bank_slot` and rejects `is_view`/`set_view`/`adopt_borrowed`/`is_slot_borrowed`), the static-state API guard (`test_api_functions_with_static_state_are_out_of_line`), expanded Cython/PXD exclusion guards, typed-empty/strict-access/get_data contracts, `get_alignment(MemType::Both)` throws/non-Both positive checks, `test_alloc_alignment_and_low_level_api`, qacc closures and `test_sync_and_mutations`, plus the ownership/`set_mem_type` guards and `NonPlainElement` shared relocation/exception paths (`test_memory_type_change_ownership_rules`, `test_non_plain_vector_shared_type_change`); the public-surface guard also checks the ownership/constructor/special-member shape, private `Memory::set_mem_type` with `qerr`/no `ref_count == 1`, `MemoryView::adopt_owned(const Long size...)`, public `set_mem_type`/`set_slot_mem_type`, the removal of `memory_bank_set_mem_type`, and vector non-plain relocation via `relocate_non_plain_elements`; the qlat no-Both-probe/sync-helper guard, wrapper/FieldG/`vector_gpu` rejection guards, Cython/PXD `p_acc` guard, and the qlat static-state API guard (6 qlat contract tests), and 11 Geometry copy-on-write tests in `test_geometry_cow.py` (including `test_no_field_selected_view_apis`, the C++ FieldG owned/external alias and `set_field_from_pointer` external-sharing checks, and `test_copy_without_data_allocates_fresh_metadata_preserving_objects`). The task-239 `memory.h` header split and the task-245/250/253/257/260/262 C++ memory changes left the Python API surface unchanged. For the current CUDA-memory fix, geometry-box `Both`, LatData MPI shared-copy, smear/prop_smear box-Both and `IsBasicFieldType<uint8_t>` removal pass, current evidence is the compressed-eigen Char build: the final default build (`tmp/task-uint8-default5.log`, exit 0, 11 builds, docs derivation included) reports qlat **195 passed, 2 skipped, 592 subtests** in 8.58 s and links result `/nix/store/ibyfnjjlqgnb6spzy3p7537gld68zgqs-qlat-jhub-env`; qlat-utils is cached there from the passing `tmp/task-uint8-default3.log` check **694 passed, 3083 subtests** in 9.41 s, and the direct final-env run (`tmp/task-uint8-qlat-utils-final.log`) reports **694 passed** in 8.86 s (no subtest count in the direct environment). The `IsBasicFieldType<uint8_t>` compatibility specialization is removed and `IsBasicDataType<uint8_t>` is retained for raw bytes; `CompressedEigenSystemData` now derives from `FieldT<Char>`, with the four compressed-eigen byte I/O boundaries in `commpressed-eigen-io.cpp` using `Vector<Char>`/`ConstVector<Char>` and `uint8_t` views. The updated guards assert `IsBasicDataType<uint8_t>::value && !IsBasicFieldType<uint8_t>::value && IsBasicFieldType<uint8_t>::dtype == DataType::None`; `test_lat_data_compat.py` data-type header compatibility counts are now 9 `value=true` and 5 `is_complex=false` (10->9, 6->5) with `assertNotIn("struct IsBasicFieldType<uint8_t>", dtype_header)`, and `test_lat_data.py` updates its `is_complex=false` count 6->5 plus the same assertNotIn (no new tests/examples; test counts are unchanged). The targeted `CompressedEigenSystemData` probe compiles and runs clean (`tmp/task-uint8-compressed-probe-compile-final.log`, `tmp/task-uint8-compressed-probe-run-final.log`, CHECK `compressed-eigen Char storage: end_offset=18704 bytes=18704 crc=1919076941 roundtrip=true`), exercising init, `get_elem` byte alias, all four adapted boundaries and the trait checks. No CUDA/cudasupport builds were run for this change (default requested; the gate will verify); the source state's final lint and diff checks are clean (`tmp/task-uint8-lint-final.log`: `No changes needed.`; `tmp/task-uint8-diffcheck-final.log`); the full `--group tests` gate was **held**; this docs-only pass makes no source/test/example/commit edits and does not rerun builds, tests, lint, the full-tree diff or the gate. Test details: qlat remains **197 tests** (46 + 16 + 32 + 15 + 66 + 5 + 6 + 11; no new test) and qlat-utils remains **694 tests / 3083 subtests** (22 modules). The uint8_t-removal guards in `test_data_view_error_taxonomy.cpp` (new static_assert) and `test_lat_data_compat.py`/`test_lat_data.py` (header `value=true` 10->9, `is_complex=false` 6->5, and `assertNotIn` for the removed field trait; `test_lat_data.py` also has lint normalization only) pass; existing test details: qlat-utils `TestExtendedDataTypeClass` (2 tests: `test_extended_members_and_derived_metadata`, `test_extended_aliases_and_latdata_rejection`); qlat `test_ref_parity.py` has 46 tests including `TestSmearParity.test_prop_smear_standard_constant_field_is_preserved` (2 subtests for spatial/time smearing); `TestCoordinateContainers` (4 tests: `test_elemtype_metadata_and_type_classes`, `test_generic_dtype_forms_and_removed_factory_names`, `test_coordinate_field_buffers_copy_and_assign`, `test_coordinate_selected_field_and_points_buffers`), `TestGenericFieldCythonGuards` (2 tests: `test_no_templated_cython_field_declarations`, `test_field_handles_are_generic_non_template_classes`), `TestSelectedPointsAdapter.test_pselprop_default_multiplicity_advanced_setitem`, `test_geometry_cow.py`'s `test_copy_without_data_allocates_fresh_metadata_preserving_objects` and C++ `test_geometry_box_both_lifecycle` harness, and `TestGlbSumLatData.test_glb_sum_method_preserves_source` (all six dtypes, 1 and 2 ranks) with the extended `test_glb_sum_copy_all_dtypes_and_shapes` source-preservation assertion after `q.glb_sum` dispatch. The C++ `examples-cpp/lat-data` probe continues to verify shared copy construction and independent deep assignment. Previous evidence is historical: the smear-fix build (`tmp/task202f-smear-fix-default1.log`, `tmp/task202f-smear-fix-cuda1.log`, `tmp/task202f-smear-fix-cudasupport1.log`, each exit 0, 11 builds: qlat 195+2 skipped/592 subtests in 8.44/25.33/25.25 s; qlat-utils unchanged/cache-hit from LatData-MPI evidence 694/3083 in 9.12/37.94 s) with 4-rank `smear-tests` passes (`tmp/task202f-smear-fixed-default.log`, `-cuda.log`, `-cudasupport.log`, checkdiff files 0 bytes), 2-rank `prop-smear`/`smear-api` passes (`tmp/task202f-prop-smear-{cuda,cudasupport}.log`, `tmp/task202f-smear-api-{cuda,cudasupport}.log`) and the new `TestSmearParity` pre-fix CUDA/cudasupport failures (`tmp/task202f-newtest-prefix-{cuda,cudasupport}.log`) vs post-fix 1/2-rank passes (`tmp/task202f-newtest-default.log`, `tmp/task202f-newtest-2rank-{default,cuda,cudasupport}.log`); the LatData-MPI-copy build (`tmp/latdata-mpi-copy-default1.log`, exit 0, 12 builds: qlat-utils 694/3083 in 9.12 s, qlat 194+2 skipped/590 in 8.43 s; `tmp/latdata-mpi-copy-cuda1.log`, exit 0, 12 builds: qlat-utils-cuda 694/3083 in 37.94 s, qlat-cuda 194+2 skipped/590 in 24.24 s) with its 2-rank targeted `glb_sum` 11 passed/55 deselected, full 2-rank `test_lat_data.py` 66 passed per rank and 2-rank `docs-lat_data.py`/`lat-data-mpi-collectives.py` passes; the geometry-build default/CUDA runs (`tmp/geobox-build-default4.log`: qlat-utils 694/3083 in 9.14 s, qlat 193+2 skipped/584 in 8.65 s; `tmp/geobox-build-cuda1.log`: qlat-utils-cuda 694/3083 in 39.19 s, qlat-cuda 193+2 skipped/584 in 24.26 s) and their example passes (`tmp/geobox-qtopo-cuda.log`, `tmp/geobox-lat-data-default2.log`, `tmp/geobox-lat-data-cuda2.log`); the pre-geometry build14 evidence (`tmp/build-current14.log`, `tmp/build-current14-cuda.log`: qlat-utils 694/3083 in 9.14 s / 38.02 s, qlat 193+2 skipped/584 in 7.75 s / 22.74 s) and the old C++ `lat-data --cuda` run in `tmp/geobox-lat-data-cuda.log` (wrapper exit 0 but 2 probe failures) are also historical; the earlier targeted serial CUDA rerun of 3 tests (build14) was not rerun for later passes. The previous build10 evidence (qlat-utils 694/3083 in 9.81 s, qlat 192+2 skipped/584 in 7.72 s) and build20 evidence (qlat-utils 694/3083 in 9.14 s, qlat 188+2 skipped/572 in 6.97 s) are historical. The C++ API/static and view/geometry/`is_copy` cleanup also leaves every Python name and signature unchanged. qlat-ref remains 423 tests / 226 subtests (unchanged; its 41.74 s timing was measured in the fresh task-130 environment; see the package Self-Checks pages).
- **Enumeration:** public submodules were enumerated with `pkgutil`/`importlib`; functions and methods were inspected with runtime `inspect.signature()` (the Cython build uses `binding=True, embedsignature=True`); `qlat_ref.__all__` (96 entries) is authoritative for the `qlat_ref` top level. `qlat` and `qlat_utils` define no top-level `__all__`; their real public surface was derived by filtering runtime exports to package-owned objects (`__module__` inside the package), dropping internal module-local `class q` helpers and leaked third-party imports.
- **Cython constructors:** constructor signatures for Cython `cdef` classes come from the workspace `.pyx` source (`__init__`, then `__cinit__`, or the implicit no-argument constructor; qlat_utils modules that still use `.pyx.in` templates are read from the template), with Cython type annotations and `not None` constraints omitted so signatures read as normal Python signatures. Pure-Python class constructors come from `inspect.signature()`. `QFile` and `QarFile` are keyword-only in source and were runtime-verified to reject positional arguments (their installed Cython class docstrings show a stale positional-first form).
- **Descriptions:** class/function purposes and caveats come from runtime docstrings and the repository docs (`docs/qlat-utils/`, `docs/qlat/`, `docs/qlat-ref/`). No package source was modified for this inventory.

(about-conventions)=
### Conventions and notation

- **Function entries** are rows in three-column tables `Function | Signature | Module`. The `Module` column gives the defining module; the signature text preserves defaults, keyword-only markers (`*`), positional-only markers (`/`), varargs (`*args`/`**kwargs`), and return annotations where present.
- **Class entries** are `####` blocks headed by an explicit anchor and the class name, with a **Constructor** line (the class call signature; accepted forms are listed for `*args` constructors), **Module**, **Base**/inheritance, **Purpose**, and public attributes or operator notes where the package inventory provides them. Method tables are `Method | Signature | Origin/Notes`. Method signatures preserve defaults and keyword-only markers; `qlat_utils` and `qlat_ref` rows show the explicit receiver (`self`), while `qlat` rows omit the receiver.
- **Public methods only.** Method tables contain public, non-constructor methods, including inherited public methods (marked with their origin or base class). Operators/dunders and private names are excluded from function/method tables; public attributes/properties are documented as attributes, not methods. A few user-facing operator notes and one interface caveat (inversion is invoked with `inverter * prop_src`) are retained in class blocks as documentation. Inherited method sets are not repeated where a base-class cross-reference is the design; the full method interface is preserved by the referenced table.
- **Module-only entries.** `†` marks a function row whose name is not exported at the package top level: in `qlat_utils` it must be reached through its defining submodule; in `qlat` it is written `qlat.<module>.<name>` rather than `q.<name>` and also carries `†`; in `qlat_ref` it is not in `qlat_ref.__all__` (the seven `qlat_ref.rng` helpers). Module-only classes are marked in their class blocks (`Buffer`, `HmcParams` and `MpPoolSingle` in `qlat_utils`; none in `qlat` or `qlat_ref`). Some `qlat_ref` rows document a module-only object whose name is also bound at top level to a different object (`qlat_ref.gauge_fixing.fix_*` versus the `qlat_ref.gauge` wrappers; `qlat_ref.gauge.get_gauge_functional`/`get_gauge_divergence` versus the `qlat_ref.observables` versions); those cases are identified by the `Module` column and alias notes rather than by `†`.
- **Package qualification.** In Section 1 (`qlat_utils`) and Section 3 (`qlat_ref`) function names are shown as defined in their module. In Section 2 (`qlat`), `q.<name>` denotes a name exported at the `qlat` package top level (`import qlat as q`), `qlat.<module>.<name>` denotes a module-only name, and `†` repeats the module-only marker.
- **Data names.** Non-callable public constants, configuration dictionaries, type tuples, and exported runtime-state slots are listed separately in their package's data group and are not counted in function/class totals.
- **Aliases and re-exports.** `qlat_utils` is canonical: all 378 public `qlat_utils` callables (45 classes + 333 functions) and its shared data names are re-exported identically by `qlat`, so Section 2 lists only `qlat`-owned APIs and never duplicates them. The three `qlat_utils`/`qlat` name collisions (`q`, `c`, `utils_io`) are documented in Section 2's package notes. `qlat_ref` is an independent pure-NumPy package; its `qlat_ref.gauge` facade re-exports and alias accounting are documented in Section 3.11 and Appendix A.3.

(about-reading)=
### Reading guide

- Use the [Table of contents](#toc) to jump to a package or domain group, and the [Class index](#class-index) to jump directly to any of the 97 public classes.
- Start with **Section 1 (`qlat_utils`)** for the shared foundation (coordinates, matrices, RNG, LatData, QAR, jackknife and fitting, caches, plotting, utilities); **Section 2 (`qlat`)** covers only `qlat`-owned APIs on top of that foundation; **Section 3 (`qlat_ref`)** covers the independent pure-NumPy reference package.
- Each package section opens with package-specific scope/source notes and ends with its numbered domain groups. Each group has a one-sentence purpose; class blocks follow the prose or function tables for that group. The field type group documents the generic top-level `Field`/`SelectedField`/`SelectedPoints` classes and their bases; there are no generated per-element class families or family tables.
- Different packages' function names sometimes coincide (for example `RngState`, `Geometry`, and `ColorMatrix` appear in more than one package); use the package sections and the `Module` column to disambiguate. Counts, row counts, and alias reconciliation are in [Appendix A](#appendix-a).

(toc)=
## Table of contents

- [About this inventory](#about)
  - [Purpose and scope](#about-purpose)
  - [Extraction basis](#about-basis)
  - [Conventions and notation](#about-conventions)
  - [Reading guide](#about-reading)
- [Class index](#class-index)
- [1. qlat_utils](#pkg-qlat-utils)
  - [1.1 Runtime display, timing, and diagnostics](#sec-1-1)
  - [1.2 Parallel execution, multiprocessing, and MPI node helpers](#sec-1-2)
  - [1.3 Coordinates, modular arithmetic, and lattice geometry](#sec-1-3)
  - [1.4 Fixed-size matrices, element types, and propagator conversion](#sec-1-4)
  - [1.5 Random numbers and data signatures](#sec-1-5)
  - [1.6 Data values, interpolation, statistics, and value formatting](#sec-1-6)
  - [1.7 All-mode averaging (AMA)](#sec-1-7)
  - [1.8 Jackknife and resampling analysis](#sec-1-8)
  - [1.9 Correlation-matrix fitting (`q_fit_corr`, `q_fit_corr_2`)](#sec-1-9)
  - [1.10 HLT spectral reconstruction (`q_hlt_reconstruction`)](#sec-1-10)
  - [1.11 Filesystem and path utilities](#sec-1-11)
  - [1.12 QAR archives and virtual files](#sec-1-12)
  - [1.13 LatData containers and lattice-data I/O](#sec-1-13)
  - [1.14 JSON serialization and persistent file I/O](#sec-1-14)
  - [1.15 Caches and memoization](#sec-1-15)
  - [1.16 Plotting and data-table utilities (`qplot`)](#sec-1-16)
  - [1.17 Environment, CLI parsing, testing, and miscellaneous utilities](#sec-1-17)
  - [1.18 Top-level non-callable public data (not counted in function/class totals)](#sec-1-18)
- [2. qlat](#pkg-qlat)
  - [2.1 Lattice geometry](#sec-2-1)
  - [2.2 Field type hierarchy, generic classes and domain aliases](#sec-2-2)
  - [2.3 Field selection, shifting, expansion and communication](#sec-2-3)
  - [2.4 Field operations, FFT, analysis, truncation and double helpers](#sec-2-4)
  - [2.5 Field I/O](#sec-2-5)
  - [2.6 Gauge fields, gauge fixing and topology](#sec-2-6)
  - [2.7 Smearing and Wilson flow](#sec-2-7)
  - [2.8 Fermion, QM and scalar actions; FTHMC](#sec-2-8)
  - [2.9 Pure-gauge HMC](#sec-2-9)
  - [2.10 CGFHMC schedules and momentum refresh](#sec-2-10)
  - [2.11 Propagators, sources and contractions](#sec-2-11)
  - [2.12 Muon-line integrals](#sec-2-12)
  - [2.13 Inverters](#sec-2-13)
  - [2.14 Instanton-map analysis](#sec-2-14)
  - [2.15 Point-set splitting and distance trees](#sec-2-15)
  - [2.16 MPI, distributed arrays and runtime control](#sec-2-16)
  - [2.17 Legacy vector utilities (module-only)](#sec-2-17)
  - [2.18 Package-level data and configuration](#sec-2-18)
  - [2.19 Module index](#sec-2-19)
- [3. qlat_ref](#pkg-qlat-ref)
  - [3.1 Lattice coordinates, geometry and constants](#sec-3-1)
  - [3.2 Colour-matrix algebra and unitarity helpers](#sec-3-2)
  - [3.3 Field types and the NumPy array bridge](#sec-3-3)
  - [3.4 Gauge functionals, gauge fixing and convergence monitors](#sec-3-4)
  - [3.5 Gauge action](#sec-3-5)
  - [3.6 Gauge smearing](#sec-3-6)
  - [3.7 Wilson flow, stout smearing and energy density](#sec-3-7)
  - [3.8 Random number generation and SHA-256 helpers](#sec-3-8)
  - [3.9 Pure-gauge HMC](#sec-3-9)
  - [3.10 Canonical gauge-fixed HMC (CGFHMC)](#sec-3-10)
  - [3.11 Historical gauge facade (`qlat_ref.gauge`)](#sec-3-11)
  - [3.12 Public module-level constants and defaults](#sec-3-12)
- [4. Scope notes and exclusions](#scope-notes)
- [Appendix A. Coverage summary](#appendix-a)
  - [A.1 qlat_utils](#app-a-1)
  - [A.2 qlat](#app-a-2)
  - [A.3 qlat_ref](#app-a-3)
  - [A.4 Cross-package reconciliation](#app-a-4)

(class-index)=
## Class index

Every one of the 97 public classes is linked below. `qlat_utils`, `qlat` and `qlat_ref` class entries point to their class block (the generic `Field`/`SelectedField`/`SelectedPoints` classes have their own blocks, and domain aliases link to their own blocks). Classes are ordered as they appear in the domain sections.

**qlat_utils (48 classes)**

| Group | Classes |
|---|---|
| [1.1 Runtime display, timing, and diagnostics](#sec-1-1) | [Timer](#cls-qlat-utils-timer), [TimerNone](#cls-qlat-utils-timernone), [TimerFork](#cls-qlat-utils-timerfork), [SetDisplayMethod](#cls-qlat-utils-setdisplaymethod) |
| [1.3 Coordinates, modular arithmetic, and lattice geometry](#sec-1-3) | [Coordinate](#cls-qlat-utils-coordinate), [CoordinateD](#cls-qlat-utils-coordinated) |
| [1.4 Fixed-size matrices, element types, and propagator conversion](#sec-1-4) | [ColorMatrix](#cls-qlat-utils-colormatrix), [SpinMatrix](#cls-qlat-utils-spinmatrix), [WilsonMatrix](#cls-qlat-utils-wilsonmatrix), [Buffer](#cls-qlat-utils-buffer), [DataType](#cls-qlat-utils-datatype), [ElemType](#cls-qlat-utils-elemtype), [ElemTypeColorMatrix](#cls-qlat-utils-elemtypecolormatrix), [ElemTypeWilsonMatrix](#cls-qlat-utils-elemtypewilsonmatrix), [ElemTypeNonRelWilsonMatrix](#cls-qlat-utils-elemtypenonrelwilsonmatrix), [ElemTypeIsospinMatrix](#cls-qlat-utils-elemtypeisospinmatrix), [ElemTypeSpinMatrix](#cls-qlat-utils-elemtypespinmatrix), [ElemTypeWilsonVector](#cls-qlat-utils-elemtypewilsonvector), [ElemTypeComplexD](#cls-qlat-utils-elemtypecomplexd), [ElemTypeComplexF](#cls-qlat-utils-elemtypecomplexf), [ElemTypeRealD](#cls-qlat-utils-elemtypereald), [ElemTypeRealF](#cls-qlat-utils-elemtyperealf), [ElemTypeLong](#cls-qlat-utils-elemtypelong), [ElemTypeInt](#cls-qlat-utils-elemtypeint), [ElemTypeChar](#cls-qlat-utils-elemtypechar), [ElemTypeCoordinate](#cls-qlat-utils-elemtypecoordinate), [ElemTypeCoordinateD](#cls-qlat-utils-elemtypecoordinated), [ElemTypeInt64t](#cls-qlat-utils-elemtypeint64t), [ElemTypeInt32t](#cls-qlat-utils-elemtypeint32t), [ElemTypeInt8t](#cls-qlat-utils-elemtypeint8t) |
| [1.5 Random numbers and data signatures](#sec-1-5) | [RngState](#cls-qlat-utils-rngstate) |
| [1.6 Data values, interpolation, statistics, and value formatting](#sec-1-6) | [NewDictValues](#cls-qlat-utils-newdictvalues), [ShowKwargs](#cls-qlat-utils-showkwargs), [use_kwargs](#cls-qlat-utils-usekwargs) |
| [1.7 All-mode averaging (AMA)](#sec-1-7) | [AmaVal](#cls-qlat-utils-amaval) |
| [1.8 Jackknife and resampling analysis](#sec-1-8) | [JkKwargs](#cls-qlat-utils-jkkwargs) |
| [1.9 Correlation-matrix fitting (`q_fit_corr`, `q_fit_corr_2`)](#sec-1-9) | [HmcParams](#cls-qlat-utils-hmcparams), [MpPoolSingle](#cls-qlat-utils-mppoolsingle) |
| [1.12 QAR archives and virtual files](#sec-1-12) | [QFile](#cls-qlat-utils-qfile), [QarFile](#cls-qlat-utils-qarfile), [Gobble](#cls-qlat-utils-gobble) |
| [1.13 LatData containers and lattice-data I/O](#sec-1-13) | [LatData](#cls-qlat-utils-latdata) |
| [1.14 JSON serialization and persistent file I/O](#sec-1-14) | [ExtendedEncoder](#cls-qlat-utils-extendedencoder), [ExtendedDecoder](#cls-qlat-utils-extendeddecoder), [QlatEncoder](#cls-qlat-utils-qlatencoder), [QlatDecoder](#cls-qlat-utils-qlatdecoder) |
| [1.15 Caches and memoization](#sec-1-15) | [Cache](#cls-qlat-utils-cache), [LRUCache](#cls-qlat-utils-lrucache) |

**qlat (39 classes)**

| Group | Classes |
|---|---|
| [2.1 Lattice geometry](#sec-2-1) | [Geometry](#cls-qlat-geometry) |
| [2.2 Field type hierarchy, generic classes and domain aliases](#sec-2-2) | [Field](#cls-qlat-field), [SelectedField](#cls-qlat-selectedfield), [SelectedPoints](#cls-qlat-selectedpoints), [FieldBase](#cls-qlat-fieldbase), [SelectedFieldBase](#cls-qlat-selectedfieldbase), [SelectedPointsBase](#cls-qlat-selectedpointsbase) |
| [2.3 Field selection, shifting, expansion and communication](#sec-2-3) | [FieldSelection](#cls-qlat-fieldselection), [PointsSelection](#cls-qlat-pointsselection), [SelectedShufflePlan](#cls-qlat-selectedshuffleplan), [CommMarks](#cls-qlat-commmarks), [CommPlan](#cls-qlat-commplan) |
| [2.4 Field operations, FFT, analysis, truncation and double helpers](#sec-2-4) | [FastFourierTransform](#cls-qlat-fastfouriertransform) |
| [2.5 Field I/O](#sec-2-5) | [ShuffledBitSet](#cls-qlat-shuffledbitset), [ShuffledFieldsReader](#cls-qlat-shuffledfieldsreader), [ShuffledFieldsWriter](#cls-qlat-shuffledfieldswriter) |
| [2.6 Gauge fields, gauge fixing and topology](#sec-2-6) | [GaugeField](#cls-qlat-gaugefield), [GaugeTransform](#cls-qlat-gaugetransform), [GaugeAction](#cls-qlat-gaugeaction) |
| [2.8 Fermion, QM and scalar actions; FTHMC](#sec-2-8) | [FermionAction](#cls-qlat-fermionaction), [ScalarAction](#cls-qlat-scalaraction), [QMAction](#cls-qlat-qmaction), [FlowInfo](#cls-qlat-flowinfo) |
| [2.9 Pure-gauge HMC](#sec-2-9) | [GaugeMomentum](#cls-qlat-gaugemomentum) |
| [2.11 Propagators, sources and contractions](#sec-2-11) | [FermionField4d](#cls-qlat-fermionfield4d), [Prop](#cls-qlat-prop), [SelProp](#cls-qlat-selprop), [PselProp](#cls-qlat-pselprop), [SpinProp](#cls-qlat-spinprop), [CurrentMoments](#cls-qlat-currentmoments) |
| [2.13 Inverters](#sec-2-13) | [Inverter](#cls-qlat-inverter), [InverterDomainWall](#cls-qlat-inverterdomainwall), [InverterDwfFreeField](#cls-qlat-inverterdwffreefield), [InverterGaugeTransform](#cls-qlat-invertergaugetransform), [EigSystem](#cls-qlat-eigsystem) |
| [2.14 Instanton-map analysis](#sec-2-14) | [InstantonMap](#cls-qlat-instantonmap) |
| [2.15 Point-set splitting and distance trees](#sec-2-15) | [PointsDistanceSet](#cls-qlat-pointsdistanceset), [PointsDistanceTree](#cls-qlat-pointsdistancetree) |
| [2.16 MPI, distributed arrays and runtime control](#sec-2-16) | [DistArray](#cls-qlat-distarray) |

**qlat_ref (10 classes)**

| Group | Classes |
|---|---|
| [3.1 Lattice coordinates, geometry and constants](#sec-3-1) | [Coordinate](#cls-qlat-ref-coordinate), [Geometry](#cls-qlat-ref-geometry) |
| [3.2 Colour-matrix algebra and unitarity helpers](#sec-3-2) | [ColorMatrix](#cls-qlat-ref-colormatrix) |
| [3.3 Field types and the NumPy array bridge](#sec-3-3) | [FieldColorMatrix](#cls-qlat-ref-fieldcolormatrix), [FieldRealD](#cls-qlat-ref-fieldreald), [GaugeField](#cls-qlat-ref-gaugefield), [GaugeTransform](#cls-qlat-ref-gaugetransform), [GaugeMomentum](#cls-qlat-ref-gaugemomentum) |
| [3.5 Gauge action](#sec-3-5) | [GaugeAction](#cls-qlat-ref-gaugeaction) |
| [3.8 Random number generation and SHA-256 helpers](#sec-3-8) | [RngState](#cls-qlat-ref-rngstate) |


(pkg-qlat-utils)=
## 1. qlat_utils

Canonical home of the shared core utilities; all qlat-owned public functions, classes, and public methods are listed here once. `qlat` re-exports the same 378 top-level callables (see Section 2 (`qlat`) and Appendix A.4 for the re-export mapping).

**Section scope and conventions**

- **Source of truth:** current workspace `qlat_utils` version `1.22` (Python 3.14.10), with the API refreshed from the current-tree build and enumerated with `pkgutil`/`importlib` and `inspect`; workspace `qlat-utils/qlat_utils/` `.pyx` source (and remaining `.pyx.in` templates where used) read for Cython class constructor signatures. No package source was modified for this inventory.
- **Modules (`23`):** `ama`, `c`, `cache`, `coordinate`, `cutils`, `data`, `jackknife_utils`, `json`, `lat_data`, `load_prop`, `lru_cache`, `mat`, `parallel`, `q_fit_corr`, `q_fit_corr_2`, `q_hlt_reconstruction`, `qar`, `qplot`, `rng_state`, `timer`, `types`, `utils`, `utils_io`. `c` defines no callables itself: its `__all__` (187 names = 153 functions + 32 classes + 2 data) only re-exports objects defined in the other modules, so it adds no rows.
- **Top-level vs module-only:** `†` marks a module-only function (defined in the module named in the Module column, not exported at the `qlat_utils` package top level). Unmarked entries are available both as `qlat_utils.<name>` and in their source module. Module-only classes are marked in their class block. All module-only function/class entries are counted in the coverage statement.
- **Function signatures:** rendered from runtime `inspect.signature`, including keyword-only (`*`), varargs (`*args`/`**kwargs`), and return annotations where present. Three deterministic normalizations: (1) functions wrapped by `use_kwargs(default_dict)` (the `g_*`/state/blocking jackknife functions, `show_val`, `show_val_err`) show the initial injected defaults from their default dictionaries (`default_show_val_kwargs`, `default_g_jk_kwargs`); at runtime `inspect.signature` follows the decorator's `__wrapped__` to the undecorated function and therefore reports those keyword-only parameters without defaults, so the initial defaults are restored for readability; the mutable dictionaries are documented in their groups; (2) cache functions show `ca=cache` (the global `Cache()` instance, whose dict repr is `{}` at runtime); (3) `parallel_map`/`parallel_map_sum` show `process_initialization=process_initialization` (the module function) instead of a memory address.
- **Class constructors:** shown as the class call signature. `inspect.signature` works for pure-Python classes; for Cython `cdef` classes the constructor was taken from workspace `.pyx` source (or the remaining `.pyx.in` template where used) (`__init__` or `__cinit__`, or implicit no-arg), with Cython type annotations (`cc.Bool`, `Long`, `char*`, etc.) omitted. Provenance is noted per class. `QFile(*, ...)` and `QarFile(*, ...)` are keyword-only in source and were runtime-verified to reject positional arguments (their installed Cython class docstrings show a stale positional-first form).
- **Methods:** only non-underscore, non-constructor public methods are tabled. Private/dunder methods and operators (`__getitem__`, `__add__`, `__mul__`, `__imatmul__`, `__enter__`/`__exit__`, etc.) are excluded. Inherited methods are listed with their base origin (e.g. `dict`, `json.decoder.JSONDecoder`) or cross-referenced to a base-class table (`FieldBase`, `SelectedFieldBase`, `SelectedPointsBase`).
- **Aliases/collisions:** no two top-level callables are aliases of the same object. Same-name objects in different modules, module-attribute shadowing, and re-export lists are recorded in Appendix A.1.

(sec-1-1)=
### 1.1 Runtime display, timing, and diagnostics

Logging/display functions, verbosity and display-method control, wall-clock timers, time budgets, timer decorators, and runtime/memory diagnostics from `qlat_utils.timer`, `utils`, and `cutils`.

(cls-qlat-utils-timer)=
#### Timer
- **Module:** `qlat_utils.timer`
- **Constructor:** `Timer(fname, is_verbose=False)` — *(source: `timer.pyx` `__cinit__`)*
- **Base:** `object`
- **Purpose:** C++-backed `start`/`stop` timer accumulating call count, elapsed time, and FLOPs.

| Method | Signature | Origin/Notes |
|---|---|---|
| `start` | `(self)` | defined on this class |
| `stop` | `(self)` | defined on this class |

(cls-qlat-utils-timernone)=
#### TimerNone
- **Module:** `qlat_utils.timer`
- **Constructor:** `TimerNone()` — *(source: `timer.pyx` `__cinit__`)*
- **Base:** `object`
- **Purpose:** No-op drop-in replacement for `Timer`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `start` | `(self)` | defined on this class |
| `stop` | `(self)` | defined on this class |

(cls-qlat-utils-timerfork)=
#### TimerFork
- **Module:** `qlat_utils.timer`
- **Constructor:** `TimerFork(*, show_display=10, display_tag='TimerFork', verbose=None, max_call_times_for_always_show_info=-1)`
- **Base:** `object`
- **Purpose:** Context manager that calls `timer_fork()` on entry and `timer_merge()` on exit and always restores the verbose level.
- **Methods:** none (constructor only).

(cls-qlat-utils-setdisplaymethod)=
#### SetDisplayMethod
- **Module:** `qlat_utils.utils_io`
- **Constructor:** `SetDisplayMethod()`
- **Base:** `object`
- **Purpose:** RAII-style helper that sets the display method to `py_stdout` on construction and restores the default on destruction.
- **Methods:** none (constructor only).

`Timer` decorators and `default_timer_kwargs` (module `qlat_utils.timer`; re-exported as top-level `default_timer_kwargs`) share the following default keys: `fname=None`, `is_verbose=False`, `is_flops=False`, `is_timer_fork=False`, `timer_fork_verbose=None`, `timer_fork_max_call_times_for_always_show_info=-1`, `timer_fork_show_display=10`.

| Function | Signature | Module |
|---|---|---|
| `display` | `(level, *args)` | `qlat_utils.timer` |
| `display_info` | `(*args)` | `qlat_utils.timer` |
| `displayln` | `(level, *args)` | `qlat_utils.timer` |
| `displayln_info` | `(*args)` | `qlat_utils.timer` |
| `get_actual_start_time` | `()` | `qlat_utils.timer` |
| `get_actual_total_time` | `()` | `qlat_utils.timer` |
| `get_remaining_time` | `()` | `qlat_utils.timer` |
| `get_start_time` | `()` | `qlat_utils.timer` |
| `get_time` | `()` | `qlat_utils.timer` |
| `get_time_budget` | `()` | `qlat_utils.timer` |
| `get_time_limit` | `()` | `qlat_utils.timer` |
| `get_total_time` | `()` | `qlat_utils.timer` |
| `get_verbose_level` | `()` | `qlat_utils.timer` |
| `set_actual_start_time` | `(time)` | `qlat_utils.timer` |
| `set_display_method` | `(method=None)` | `qlat_utils.timer` |
| `set_start_time` | `(time)` | `qlat_utils.timer` |
| `set_time_budget` | `(time_budget=None)` | `qlat_utils.timer` |
| `set_time_limit` | `(time_limit=None)` | `qlat_utils.timer` |
| `set_verbose_level` | `(level=None)` | `qlat_utils.timer` |
| `timer` | `(func=None, **kwargs) -> 'object'` | `qlat_utils.timer` |
| `timer_autodisplay` | `()` | `qlat_utils.timer` |
| `timer_display` | `(tag='')` | `qlat_utils.timer` |
| `timer_display_stack` | `()` | `qlat_utils.timer` |
| `timer_display_stack_always` | `()` | `qlat_utils.timer` |
| `timer_flops` | `(func)` | `qlat_utils.timer` |
| `timer_flops_fname` | `(fname)` | `qlat_utils.timer` |
| `timer_fname` | `(fname) -> 'object'` | `qlat_utils.timer` |
| `timer_fork` | `(max_call_times_for_always_show_info=-1)` | `qlat_utils.timer` |
| `timer_merge` | `()` | `qlat_utils.timer` |
| `timer_reset` | `(max_call_times_for_always_show_info=-1)` | `qlat_utils.timer` |
| `timer_verbose` | `(func)` | `qlat_utils.timer` |
| `timer_verbose_flops` | `(func)` | `qlat_utils.timer` |
| `timer_verbose_flops_fname` | `(fname)` | `qlat_utils.timer` |
| `timer_verbose_fname` | `(fname)` | `qlat_utils.timer` |
| `displayln_info_malloc_stats` | `()` | `qlat_utils.utils` |
| `show_memory_usage` | `()` | `qlat_utils.utils` |
| `displayln_malloc_stats` | `()` | `qlat_utils.cutils` |
| `get_eigen_type` | `()` | `qlat_utils.cutils` |

(sec-1-2)=
### 1.2 Parallel execution, multiprocessing, and MPI node helpers

Multiprocessing pool helpers for parallel maps plus the node-id, rank-synchronization and consensus-error primitives used to coordinate MPI nodes (including `mpi_auto_error`).

| Function | Signature | Module |
|---|---|---|
| `call_pool_function` | `(*args, **kwargs)` | `qlat_utils.parallel` |
| `gc_collect` | `()` | `qlat_utils.parallel` |
| `gc_freeze` | `()` | `qlat_utils.parallel` |
| `gc_unfreeze` | `()` | `qlat_utils.parallel` |
| `get_q_num_mp_processes` | `()` | `qlat_utils.parallel` |
| `get_q_verbose_parallel_map` | `()` | `qlat_utils.parallel` |
| `parallel_map` | `(func, iterable, *, n_proc=None, chunksize=1, process_initialization=process_initialization, verbose=None)` | `qlat_utils.parallel` |
| `parallel_map_sum` | `(func, iterable, *, n_proc=None, sum_function=None, sum_start=None, chunksize=1, process_initialization=process_initialization, verbose=None)` | `qlat_utils.parallel` |
| `process_initialization` | `()` | `qlat_utils.parallel` |
| `set_q_num_mp_processes` | `(v)` | `qlat_utils.parallel` |
| `set_q_verbose_parallel_map` | `(v)` | `qlat_utils.parallel` |
| `sum_list` | `(res, start=None)` | `qlat_utils.parallel` |
| `trace_iter` | `(iterable, *, tag=None, step_size=None, max_idx=None, verbose_level=0)` | `qlat_utils.parallel` |
| `get_id_node` | `()` | `qlat_utils.timer` |
| `get_num_node` | `()` | `qlat_utils.timer` |
| `sync_node` | `(tag=None)` | `qlat_utils.timer` |
| `mpi_auto_error` | `(local_error='', priority=0) -> str` | `qlat_utils.timer` |

(sec-1-3)=
### 1.3 Coordinates, modular arithmetic, and lattice geometry

4-component coordinate types, periodic/modular arithmetic, index conversions, and helper functions for spatial distances, momentum phases, and epsilon tensors.

(cls-qlat-utils-coordinate)=
#### Coordinate
- **Module:** `qlat_utils.coordinate`
- **Constructor:** `Coordinate(x=None)` — *(source: `coordinate.pyx` `__init__`)*
- **Base:** `object`
- **Purpose:** 4-component integer lattice coordinate (C++ `array<Int,4>`, indexed 0–3).

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `from_index` | `(self, index, size)` | defined on this class |
| `from_list` | `(self, x)` | defined on this class |
| `r_sqr` | `(self)` | defined on this class |
| `spatial_volume` | `(self)` | defined on this class |
| `sqr` | `(self)` | defined on this class |
| `to_index` | `(self, size)` | defined on this class |
| `to_list` | `(self)` | defined on this class |
| `to_numpy` | `(self)` | defined on this class |
| `to_tuple` | `(self)` | defined on this class |
| `volume` | `(self)` | defined on this class |

(cls-qlat-utils-coordinated)=
#### CoordinateD
- **Module:** `qlat_utils.coordinate`
- **Constructor:** `CoordinateD(x=None)` — *(source: `coordinate.pyx` `__init__`)*
- **Base:** `object`
- **Purpose:** 4-component double-precision lattice coordinate.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `from_list` | `(self, x)` | defined on this class |
| `sqr` | `(self)` | defined on this class |
| `to_list` | `(self)` | defined on this class |
| `to_numpy` | `(self)` | defined on this class |
| `to_tuple` | `(self)` | defined on this class |

| Function | Signature | Module |
|---|---|---|
| `coordinate_from_index` | `(index, size)` | `qlat_utils.coordinate` |
| `index_from_coordinate` | `(x, size)` | `qlat_utils.coordinate` |
| `middle_mod_coordinate` | `(x, y, size)` | `qlat_utils.coordinate` |
| `middle_mod_coordinate_d` | `(x, y, size)` | `qlat_utils.coordinate` |
| `mod_coordinate` | `(c, size)` | `qlat_utils.coordinate` |
| `mod_coordinate_d` | `(c, size)` | `qlat_utils.coordinate` |
| `smod_coordinate` | `(c, size)` | `qlat_utils.coordinate` |
| `smod_coordinate_d` | `(c, size)` | `qlat_utils.coordinate` |
| `smod_sym_coordinate` | `(c, size)` | `qlat_utils.coordinate` |
| `smod_sym_coordinate_d` | `(c, size)` | `qlat_utils.coordinate` |
| `c_rel_mod` | `(x, size)` | `qlat_utils.utils` |
| `c_rel_mod_sqr` | `(x, size)` | `qlat_utils.utils` |
| `c_sqr` | `(x)` | `qlat_utils.utils` |
| `epsilon_tensor` | `(i, j, k, l=3)` | `qlat_utils.utils` |
| `get_r_limit` | `(total_site)` | `qlat_utils.utils` |
| `get_r_sq` | `(x_rel)` | `qlat_utils.utils` |
| `mk_epsilon_array` | `()` | `qlat_utils.utils` |
| `mk_r_list` | `(r_limit, *, r_all_limit=28.0, r_scaling_factor=5.0, dimension='3D')` | `qlat_utils.utils` |
| `mk_r_sq_interp_idx_coef_list` | `(r_list)` | `qlat_utils.utils` |
| `mk_r_sq_list` | `(r_sq_limit, dimension='3D')` | `qlat_utils.utils` |
| `mk_r_sq_list_3d` | `(r_sq_limit)` | `qlat_utils.utils` |
| `parse_grid_coordinate_str` | `(x_str)` | `qlat_utils.utils` |
| `phat_sqr` | `(q, size)` | `qlat_utils.utils` |
| `rel_mod` | `(x, size)` | `qlat_utils.utils` |
| `rel_mod_arr` | `(x, size)` | `qlat_utils.utils` |
| `rel_mod_sym` | `(x, size)` | `qlat_utils.utils` |
| `rel_mod_sym_arr` | `(x, size)` | `qlat_utils.utils` |

(sec-1-4)=
### 1.4 Fixed-size matrices, element types, and propagator conversion

The 3×3 `ColorMatrix`, 4×4 `SpinMatrix`, and 12×12 `WilsonMatrix` types with trace/multiply/add/gamma/epsilon operations, the `DataType` LatData dtype selector, the element-type descriptors and buffer type they use, and the propagator wrapper loader.

(cls-qlat-utils-colormatrix)=
#### ColorMatrix
- **Module:** `qlat_utils.mat`
- **Constructor:** `ColorMatrix()` — *(source: `mat.pyx` (implicit no-arg))*
- **Base:** `object`
- **Purpose:** 3×3 complex double color matrix (e.g. an SU(3) gauge link).

| Method | Signature | Origin/Notes |
|---|---|---|
| `adjoint` | `(self)` | defined on this class |
| `conjugate` | `(self)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `qnorm` | `(self)` | defined on this class |
| `release_buffer` | `(self, buf)` | defined on this class |
| `set_zero` | `(self)` | defined on this class |
| `transpose` | `(self)` | defined on this class |

(cls-qlat-utils-spinmatrix)=
#### SpinMatrix
- **Module:** `qlat_utils.mat`
- **Constructor:** `SpinMatrix()` — *(source: `mat.pyx` `__cinit__`)*
- **Base:** `object`
- **Purpose:** 4×4 complex double spin matrix.

| Method | Signature | Origin/Notes |
|---|---|---|
| `adjoint` | `(self)` | defined on this class |
| `conjugate` | `(self)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `qnorm` | `(self)` | defined on this class |
| `release_buffer` | `(self, buf)` | defined on this class |
| `set_zero` | `(self)` | defined on this class |
| `transpose` | `(self)` | defined on this class |

(cls-qlat-utils-wilsonmatrix)=
#### WilsonMatrix
- **Module:** `qlat_utils.mat`
- **Constructor:** `WilsonMatrix()` — *(source: `mat.pyx` `__cinit__`)*
- **Base:** `object`
- **Purpose:** 12×12 complex double spin-color matrix (e.g. a quark propagator).

| Method | Signature | Origin/Notes |
|---|---|---|
| `adjoint` | `(self)` | defined on this class |
| `conjugate` | `(self)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `g5_herm` | `(self)` | defined on this class |
| `qnorm` | `(self)` | defined on this class |
| `release_buffer` | `(self, buf)` | defined on this class |
| `set_zero` | `(self)` | defined on this class |
| `transpose` | `(self)` | defined on this class |

(cls-qlat-utils-buffer)=
#### Buffer
- **Module:** `qlat_utils.types` *(module-only; not exported at package top level)*
- **Constructor:** `Buffer(obj=None, ndim=1, itemsize=1, fmt=None, buf=None)` — *(source: `types.pyx` `__cinit__`)*
- **Base:** `object`
- **Purpose:** Cython buffer-protocol helper that exposes parent-owned memory to Python/NumPy; normally created internally by field types.
- **Notes:** `fmt` and `buf` correspond to Cython `char* fmt=NULL` / `char* buf=NULL`; type annotations are omitted.
- **Methods:** none (constructor only).

(cls-qlat-utils-datatype)=
#### DataType
- **Module:** `qlat_utils.types`
- **Constructor:** `DataType(...)` — raises `TypeError`; use the 15 singleton attributes (or the `Int64t`/`Int32t`/`Int8t` aliases), `from_str` or `from_numpy` *(source: `types.pyx` `__cinit__`)*
- **Base:** `object`
- **Purpose:** Singleton selector for the qlat-wide 15-value dtype vocabulary, mirroring the C++ `enum class qlat::DataType : std::uint32_t` (`None=0` C++-only; `ComplexD=1` through `CoordinateD=15`).  Only the six scalar members are LatData storage dtypes (`SUPPORTED_DTYPES`); the others describe field elements, selections and `DataView` buffers.  It is deliberately not an `int`; identity, equality and hash are by member.  Export paths: `qlat_utils.DataType`, `qlat_utils.types.DataType`, `qlat_utils.c.DataType`, and `qlat.DataType`/`qlat.c.DataType` through the normal re-exports.
- **Attributes:** `ComplexD`, `RealD`, `ComplexF`, `RealF`, `Long`, `Int`, `ColorMatrix`, `WilsonMatrix`, `NonRelWilsonMatrix`, `IsospinMatrix`, `SpinMatrix`, `WilsonVector`, `Char`, `Coordinate`, `CoordinateD` (singleton descriptors), plus aliases `Int64t`, `Int32t`, `Int8t`

| Method | Signature | Origin/Notes |
|---|---|---|
| `from_numpy` | `(value)` | classmethod; canonical `np.dtype(value).name` bridge for the seven leaf names `complex128`/`float64`/`complex64`/`float32`/`int64`/`int32`/`int8` (`int8` maps to `Char`); `None`/invalid dtype/`DataType` raises `TypeError`; valid but unsupported dtype raises `ValueError` |
| `from_str` | `(value)` | classmethod; member names and the `Int64t`/`Int32t`/`Int8t` aliases (canonicalized to `Long`/`Int`/`Char`); non-`str` raises `TypeError`; any other string raises `ValueError` |
| `to_numpy` | `(self)` | leaf native `np.dtype` for the member (six scalar dtypes plus matrix/vector `complex128`, `Char` `int8`, coordinates `int32`/`float64`) |
| `to_format` / `to_itemsize` / `to_shape` | `(self)` | leaf buffer format, leaf item size and component shape (`(3,3)` etc., vector `(12,)`, coordinates `(4,)`, `Char` shape `()`) |
| `to_str` | `(self)` | canonical member name; `str(dt)` returns the same; `repr(dt)` is `DataType.<member>` |

- **Notes:** `DEFAULT_DTYPE is DataType.ComplexD`; `SUPPORTED_DTYPES` is `(DataType.ComplexD, DataType.RealD, DataType.ComplexF, DataType.RealF, DataType.Long, DataType.Int)`.  `dtype=` arguments accept `DataType` only (or `None` where optional); strings, `np.dtype`, NumPy scalar classes and `ElemType*` objects raise `TypeError` at local APIs (collective load reports `ValueError`).  `LatData.dtype` is a `DataType`; `LatData.to_numpy().dtype`/`np.asarray(ld).dtype` are `np.dtype`.  Canonical NumPy dtype strings are confined to the `from_numpy`/`to_numpy` NumPy bridge (and NumPy-facing displays); pickle v1, CLI diagnostics, `dtype_name`/`dtype_from_name` and LatData diagnostics use `DataType` member names.  Pickle/copy preserve the singleton; Cython `from_enum`/`to_enum` (and `data_type_from_enum`/`data_type_to_enum`) bridge to the C++ enum.  C++ `DataType` adds the C++-only sentinel `None = 0` before the 15 valid values; `data-type.h` includes `complex.h`, `type-traits.h` and `types.h` (for the `IsBasicDataType` mappings), plus `<cstdint>`/`<string>`/`<type_traits>`, defines the six full `IsBasicLatDataType` specializations and 15 canonical `IsBasicFieldType` specializations (primaries in `type-traits.h`; `value=true`, matching `dtype`, `is_complex` true only for `ComplexD`/`ComplexF`, `ElementaryType = typename IsBasicDataType<...>::ElementaryType`, `get_type_name()` equal to the member name; unsupported types get `value=false`/`dtype=DataType::None`/`ElementaryType=IsBasicDataType<M>::ElementaryType`, so `char` maps to `Char`, and `IsBasicLatDataType<DataType::None>` is invalid template syntax because `None` is an enum value; qlat adds the compatibility-only `ManyMagneticMoments` (`projection.h`) and `RngState` (`field-rng.h`) specializations, neither of the 15 canonical tags and neither exposed through the Python type-erased Field registry), and declares the dtype helpers (`is_valid_dtype`, `is_lat_data_dtype`, `dtype_is_complex`, `dtype_is_integer`, `dtype_name`, `dtype_from_name` returning `DataType` with unknown/`"None"` -> `None` and alias canonicalization, `dtype_itemsize`, `dtype_format`, `dtype_shape`, `dtype_byte_size`, `can_cast`; all in namespace `qlat`; `dtype_name(None)` rejects with a tagged `ValueError`).  `type-traits.h` owns `QLAT_ENABLE_IF` and `QLAT_ENABLE_IF_ND`, the seven generic primary trait structs (`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`, `IsDataContainerType`, `IsBasicLatDataType`, `IsBasicFieldType`; specializations in their original headers, with `IsBasicLatDataType`'s six in `data-type.h`), and the retained `qacc.h`; `IsDataContainerType` (the former `GetBasicDataType`, removed with no alias) has primary `value=false`/`ElementaryType`/`get_type_name()` and ten qlat wrapper specializations with conditional `value` from `IsBasicDataType` (`GaugeFieldT` -> `ColorMatrixT`, `Propagator4dT` -> `WilsonMatrixT`; unsupported-inner wrappers are false); the old `is_supported_element_by_lat_data<T>()` and `data_type_from_element<T>()` helpers are removed (no aliases); the installed qlat-level `qlat/qlat/include/qlat/type-traits.h` owns the `IsMpiDataType` primary, with five specializations and helpers in `qlat/mpi.h`.  `qlat::is_same`/`qlat::is_same_v` are removed: use `std::is_same_v` directly with `<type_traits>` (152 direct uses; value-only on NVCC).  C++ uses `LatDataT<T>` with element tags and `DataView`; `LatDataT<T>`'s payload is `qlat::vector<T> res`, the `LatData` handle defaults to a `ComplexD` shape-() scalar in `Cpu` memory (preserving explicit `Uvm`/`Both`) and copy-constructs cheaply/shared, deep-copies on assignment and moves cheaply; the old concrete structs are removed.  The minimal installed `lat-data.h` includes `complex.h`, `data-type.h` and `type-traits.h` directly, declares the public static factory `LatData::from_info(const LatInfo&, const DataType)` (defined in `lib/lat-data-any.cpp`), and holds the C++ types; installed `lat-data-func.h` holds the declarations plus the 5 open-`VecS`/3 complex-factor header templates, with **no public constants, status/error enums or exception structs** (0 `inline ` definitions, 0 `LatDataT<T, B>::` definitions, 0 `QLAT_ENABLE_IF_ND`).  The canonical `encode_payload`/`decode_payload` codec is now private hidden `qlat::detail` code (declarations only in non-installed `lib/lat-data-internal.h`, definitions in `lib/lat-data-any.cpp`) and is not declared by installed headers or `everything.pxd`.  The closed helper definitions (including `get_data_const`), 5 `LatDataT` member definitions and 3 `LatData::as_typed`/`from_typed` definitions live in the private `lib/lat-data-templates-impl.h` with explicit instantiations in `lib/lat-data-templates.cpp`; the 5 non-template `LatDim` helpers are `API` definitions in `lib/lat-data.cpp`; `lat_info_size`/`lat_data_size` keep their defaults only in the header.  `LatDataT` is guarded at its class head with `QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` (second defaulted bool class parameter; in-class `static_assert` retained; layout unchanged; default uses mangle as `LatDataT<T, true>`); the 29 element helpers and 14 split helpers are unguarded plain templates; 100 `QLAT_ENABLE_IF` and 28 `QLAT_ENABLE_IF_ND` uses (8 in the private LatData impl: 5 member + 3 complex-factor definitions; 16 in qlat core.h: SelectedPoints definition plus 15 out-of-line Field/SelectedField/SelectedPoints definitions; 4 in handle.h: ConstVector/ConstArray definitions plus out-of-line Vector::as_const/Array::as_const), 0 direct `std::enable_if_t` function guards; the class-arity/mangled-name change requires a full rebuild.  Public C++ errors are standard tagged `std::invalid_argument`/`std::runtime_error` with `"<PythonExceptionName>: "` `what()` prefixes (`ValueError`/`TypeError`/`BufferError`/`FileNotFoundError`/`OSError`/`RuntimeError`), mapped/stripped by `qlat_latdata_handler` (all `except +` declarations; no private bridge); the old public error structs/enums are removed, `check_consistency(const LatInfo&, DataType)` returns an empty string or the raw first metadata error, and a few C++-only/transport families remain intentionally untagged.  `qnorm` is approximate-only (`RealD`/Python float for all six dtypes; former exact integer qnorm removed).  Read-only accessors return `ConstVector` (`get_elems_const`, `lat_data_get_const`, the 19 `get_data_const` overloads; `Vector::as_const()` returns `ConstVector` and `Array::as_const()` returns the new `ConstArray`, one-way; public data containers `Handle`/`ConstHandle`/`Vector`/`ConstVector`/`Array`/`ConstArray`/`vector`/`box` are guarded derived classes over unguarded generic bases with 10 `IsDataVectorType` specializations including `ConstVector`/`ConstArray`; no new `get_data`/`get_data_const` overloads), mutable `get_data`/write paths remain `Vector`, and raw-byte `get_data`/`get_data_const(DataView)` are C++-only.  Cython preflight before `bcast`/collective `load` uses public `mpi_auto_error` (local path/dtype/root priority 4, receiver view priority 3; all ranks raise the selected mapped error; old local-status helpers removed); C++ `bcast(LatData&, Int)`/`glb_sum_in_place(LatData&)` return `Int` (0 = success), Python `bcast`/`glb_sum_in_place` return self and `glb_sum` returns a copy.  See `docs/qlat-utils/qlat_types.md`, `docs/qlat-utils/qlat_lat_data.md`, `docs/qlat-utils/qlat_timer.md` and `docs/contents/latdata-migration.md`.


(cls-qlat-utils-elemtype)=
#### ElemType
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemType()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `object`
- **Purpose:** Base class for element-type descriptors; subclasses carry `name`, `sizeof_m`, and `py_*` static metadata methods.
- **Attributes:** `name = ''`
- **Methods:** none (constructor only).

##### Shared `ElemType` descriptor methods

The five static methods below are defined on each of the 18 concrete `ElemType` subclasses (15 canonical element types plus the `Int64t`/`Int32t`/`Int8t` aliases, including `ElemTypeCoordinate`/`ElemTypeCoordinateD`); `ElemType` itself defines no public methods.

| Method | Signature | Origin/Notes |
|---|---|---|
| `py_format` | `()` | `staticmethod`, defined on each concrete subclass |
| `py_itemsize` | `()` | `staticmethod`, defined on each concrete subclass |
| `py_ndim` | `()` | `staticmethod`, defined on each concrete subclass |
| `py_shape` | `()` | `staticmethod`, defined on each concrete subclass |
| `py_size` | `()` | `staticmethod`, defined on each concrete subclass |

(cls-qlat-utils-elemtypecolormatrix)=
#### ElemTypeColorMatrix
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeColorMatrix()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `ColorMatrix` type.
- **Attributes:** `name = 'ColorMatrix'`, `sizeof_m = 144`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypewilsonmatrix)=
#### ElemTypeWilsonMatrix
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeWilsonMatrix()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `WilsonMatrix` type.
- **Attributes:** `name = 'WilsonMatrix'`, `sizeof_m = 2304`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypenonrelwilsonmatrix)=
#### ElemTypeNonRelWilsonMatrix
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeNonRelWilsonMatrix()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `NonRelWilsonMatrix` type.
- **Attributes:** `name = 'NonRelWilsonMatrix'`, `sizeof_m = 576`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypeisospinmatrix)=
#### ElemTypeIsospinMatrix
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeIsospinMatrix()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `IsospinMatrix` type.
- **Attributes:** `name = 'IsospinMatrix'`, `sizeof_m = 64`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypespinmatrix)=
#### ElemTypeSpinMatrix
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeSpinMatrix()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `SpinMatrix` type.
- **Attributes:** `name = 'SpinMatrix'`, `sizeof_m = 256`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypewilsonvector)=
#### ElemTypeWilsonVector
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeWilsonVector()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `WilsonVector` type.
- **Attributes:** `name = 'WilsonVector'`, `sizeof_m = 192`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypecomplexd)=
#### ElemTypeComplexD
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeComplexD()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `ComplexD` type.
- **Attributes:** `name = 'ComplexD'`, `sizeof_m = 16`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypecomplexf)=
#### ElemTypeComplexF
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeComplexF()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `ComplexF` type.
- **Attributes:** `name = 'ComplexF'`, `sizeof_m = 8`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypereald)=
#### ElemTypeRealD
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeRealD()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `RealD` type.
- **Attributes:** `name = 'RealD'`, `sizeof_m = 8`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtyperealf)=
#### ElemTypeRealF
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeRealF()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `RealF` type.
- **Attributes:** `name = 'RealF'`, `sizeof_m = 4`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypelong)=
#### ElemTypeLong
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeLong()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Long` type.
- **Attributes:** `name = 'Long'`, `sizeof_m = 8`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypeint)=
#### ElemTypeInt
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeInt()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Int` type.
- **Attributes:** `name = 'Int'`, `sizeof_m = 4`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypechar)=
#### ElemTypeChar
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeChar()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Char` type.
- **Attributes:** `name = 'Char'`, `sizeof_m = 1`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypecoordinate)=
#### ElemTypeCoordinate
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeCoordinate()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Coordinate` type (4-component int32, leaf shape `(4,)`, `sizeof_m = 16`).
- **Attributes:** `name = 'Coordinate'`, `sizeof_m = 16`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypecoordinated)=
#### ElemTypeCoordinateD
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeCoordinateD()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `CoordinateD` type (4-component float64, leaf shape `(4,)`, `sizeof_m = 32`).
- **Attributes:** `name = 'CoordinateD'`, `sizeof_m = 32`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypeint64t)=
#### ElemTypeInt64t
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeInt64t()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Int64t` type.
- **Attributes:** `name = 'Int64t'`, `sizeof_m = 8`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypeint32t)=
#### ElemTypeInt32t
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeInt32t()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Int32t` type.
- **Attributes:** `name = 'Int32t'`, `sizeof_m = 4`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

(cls-qlat-utils-elemtypeint8t)=
#### ElemTypeInt8t
- **Module:** `qlat_utils.types`
- **Constructor:** `ElemTypeInt8t()` — *(source: `types.pyx` (implicit no-arg))*
- **Base:** `qlat_utils.types.ElemType`
- **Purpose:** Element-type descriptor for the C++ `Int8t` type.
- **Attributes:** `name = 'Int8t'`, `sizeof_m = 1`
- **Methods:** the five shared `ElemType` descriptor staticmethods (`py_format()`, `py_itemsize()`, `py_ndim()`, `py_shape()`, `py_size()`), each defined on this class; see the shared table above.

`Buffer`, `DataType` and the `ElemType` family belong to module `qlat_utils.types`; `load_prop` is its own module.

| Function | Signature | Module |
|---|---|---|
| `as_wilson_matrix` | `(x)` | `qlat_utils.mat` |
| `as_wilson_matrix_g5_herm` | `(x)` | `qlat_utils.mat` |
| `benchmark_matrix_functions` | `(count)` | `qlat_utils.mat` |
| `get_gamma_matrix` | `(mu)` | `qlat_utils.mat` |
| `mat_add_cm_cm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_add_sm_sm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_add_wm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_epsilon_contraction_wm_wm_wm` | `(v_s1, b_s1, v_s2, b_s2, v_s3, b_s3, wm1, wm2, wm3)` | `qlat_utils.mat` |
| `mat_mul_a_cm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_a_sm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_a_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_cm_cm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_cm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_sm_sm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_sm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_wm_cm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_wm_sm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_mul_wm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_cm` | `(v)` | `qlat_utils.mat` |
| `mat_tr_cm_cm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_cm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_sm` | `(v)` | `qlat_utils.mat` |
| `mat_tr_sm_sm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_sm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_wm` | `(v)` | `qlat_utils.mat` |
| `mat_tr_wm_cm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_wm_sm` | `(v1, v2)` | `qlat_utils.mat` |
| `mat_tr_wm_wm` | `(v1, v2)` | `qlat_utils.mat` |
| `wilson_matrix_g5_herm` | `(x)` | `qlat_utils.mat` |
| `load_prop` | `(x)` | `qlat_utils.load_prop` |

(sec-1-5)=
### 1.5 Random numbers and data signatures

Deterministic SHA-256-based RNG state (`RngState`), permutation/selection helpers, and value-independent data-signature functions.

(cls-qlat-utils-rngstate)=
#### RngState
- **Module:** `qlat_utils.rng_state`
- **Constructor:** `RngState(x=None, y=None)` — *(source: `rng_state.pyx` `__init__`)*
- **Base:** `object`
- **Purpose:** Deterministic SHA-256-based random-number state supporting seeding, splitting, copying, and scalar/array generation.

| Method | Signature | Origin/Notes |
|---|---|---|
| `c_rand_gen` | `(self, size)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `g_rand_arr` | `(self, shape)` | defined on this class |
| `g_rand_gen` | `(self, center=0.0, sigma=1.0)` | defined on this class |
| `get_state` | `(self)` | defined on this class |
| `rand_arr` | `(self, shape)` | defined on this class |
| `rand_gen` | `(self)` | defined on this class |
| `select` | `(self, seq)` | defined on this class |
| `set_state` | `(self, state)` | defined on this class |
| `split` | `(self, seed)` | defined on this class |
| `u_rand_arr` | `(self, shape)` | defined on this class |
| `u_rand_gen` | `(self, lower=0.0, upper=1.0)` | defined on this class |

| Function | Signature | Module |
|---|---|---|
| `get_data_sig` | `(x, rs)` | `qlat_utils.rng_state` |
| `random_permute` | `(l, rs)` | `qlat_utils.rng_state` |
| `get_data_sig_arr` | `(x, rs, sig_len)` | `qlat_utils.utils` |

(sec-1-6)=
### 1.6 Data values, interpolation, statistics, and value formatting

Context-manager types, interpolation helpers, basic averages/errors/blocking, and LaTeX/plain value formatting. The former `qlat_utils.data` wrapper class is removed; use `LatData` with writable `np.asarray(ld)` views for array arithmetic, and the module's helper functions below remain available.

(cls-qlat-utils-newdictvalues)=
#### NewDictValues
- **Module:** `qlat_utils.data`
- **Constructor:** `NewDictValues(dictionary, **kwargs)`
- **Base:** `object`
- **Purpose:** Context manager temporarily overriding keys in a dictionary and restoring them on exit.
- **Methods:** none (constructor only).

(cls-qlat-utils-showkwargs)=
#### ShowKwargs
- **Module:** `qlat_utils.data`
- **Constructor:** `ShowKwargs(**kwargs)`
- **Base:** `qlat_utils.data.NewDictValues`
- **Purpose:** Context manager temporarily overriding entries of `default_show_val_kwargs`.
- **Methods:** none (constructor only).

(cls-qlat-utils-usekwargs)=
#### use_kwargs
- **Module:** `qlat_utils.data`
- **Constructor:** `use_kwargs(default_kwargs, keys=None)`
- **Base:** `object`
- **Purpose:** Decorator object that merges a default-kwargs dictionary into a function's keyword arguments; used for `default_show_val_kwargs` and `default_g_jk_kwargs`.
- **Notes:** Source sets `self.keys = None` regardless of the `keys` argument in this build.
- **Methods:** none (constructor only).

`show_val` and `show_val_err` are wrapped by `use_kwargs(default_show_val_kwargs)`; the defaults shown are the initial values from `mk_show_val_kwargs()` (also the initial contents of `default_show_val_kwargs`, which `ShowKwargs` can temporarily override). `use_kwargs` is the shared decorator class.

| Function | Signature | Module |
|---|---|---|
| `average` | `(data_list)` | `qlat_utils.data` |
| `average_ignore_nan` | `(value_arr_list)` | `qlat_utils.data` |
| `avg_err` | `(data_list, *, eps=1, block_size=1)` | `qlat_utils.data` |
| `block_data` | `(data_list, block_size, is_overlapping=True)` | `qlat_utils.data` |
| `check_zero` | `(x)` | `qlat_utils.data` |
| `err_sum` | `(*vs)` | `qlat_utils.data` |
| `filter_np_results` | `(val)` | `qlat_utils.data` |
| `fsqr` | `(data)` | `qlat_utils.data` |
| `fsqrt` | `(data)` | `qlat_utils.data` |
| `get_threshold_i_arr` | `(data_arr, threshold_arr, axis=-1)` | `qlat_utils.data` |
| `get_threshold_idx` | `(arr, threshold)` | `qlat_utils.data` |
| `get_threshold_x_arr` | `(data_arr, data_x_arr, threshold_arr, axis=-1)` | `qlat_utils.data` |
| `get_val_exp` | `(val, exp=0)` | `qlat_utils.data` |
| `interp` | `(data_arr, i_arr, axis=-1)` | `qlat_utils.data` |
| `interp_i_arr` | `(data_x_arr, x_arr)` | `qlat_utils.data` |
| `interp_x` | `(data_arr, data_x_arr, x_arr, axis=-1)` | `qlat_utils.data` |
| `interpolate` | `(data_arr, i_arr)` | `qlat_utils.data` |
| `interpolate_list` | `(data_arr, i)` | `qlat_utils.data` |
| `mk_show_val_kwargs` | `()` | `qlat_utils.data` |
| `partial_sum` | `(x, *, is_half_last=False)` | `qlat_utils.data` |
| `partial_sum_list` | `(x, *, is_half_last=False)` | `qlat_utils.data` |
| `qnorm` | `(x)` | `qlat_utils.data` |
| `show_val` | `(val, *, is_latex=True, num_float_digit=None, num_exp_digit=None, exponent=None)` | `qlat_utils.data` |
| `show_val_err` | `(val_err, *, is_latex=True, num_float_digit=None, num_exp_digit=None, exponent=None)` | `qlat_utils.data` |
| `mk_interp_tuple` | `(x, x0, x1, x_idx)` | `qlat_utils.utils` |
| `set_unit` | `(x, coef=1.0)` | `qlat_utils.utils` |
| `set_zero` | `(x)` | `qlat_utils.utils` |
| `show` | `(x)` | `qlat_utils.utils` |
| `sqr` | `(x)` | `qlat_utils.utils` |
| `unitarize` | `(x)` | `qlat_utils.utils` |

(sec-1-7)=
### 1.7 All-mode averaging (AMA)

All-mode averaging values, operations, extraction, merging, and counting helpers.

(cls-qlat-utils-amaval)=
#### AmaVal
- **Module:** `qlat_utils.ama`
- **Constructor:** `AmaVal(val=None, corrections=None)`
- **Base:** `object`
- **Purpose:** All-mode averaging value holding the sloppy result (`val`) and correction terms (`corrections`).
- **Methods:** none (constructor only).

| Function | Signature | Module |
|---|---|---|
| `ama_apply` | `(f, *args)` | `qlat_utils.ama` |
| `ama_apply1` | `(f, x)` | `qlat_utils.ama` |
| `ama_apply1_corrections` | `(f, x)` | `qlat_utils.ama` |
| `ama_apply2` | `(f, x, y)` | `qlat_utils.ama` |
| `ama_apply2_ama_val` | `(f, x, y)` | `qlat_utils.ama` |
| `ama_apply2_l` | `(f, x, y)` | `qlat_utils.ama` |
| `ama_apply2_l_ama_val` | `(f, x, y)` | `qlat_utils.ama` |
| `ama_apply2_r` | `(f, x, y)` | `qlat_utils.ama` |
| `ama_apply2_r_ama_val` | `(f, x, y)` | `qlat_utils.ama` |
| `ama_counts` | `(x)` | `qlat_utils.ama` |
| `ama_extract` | `(x, *, is_sloppy=False)` | `qlat_utils.ama` |
| `ama_extract_ama_val` | `(x, *, is_sloppy=False)` | `qlat_utils.ama` |
| `ama_list` | `(*args)` | `qlat_utils.ama` |
| `ama_msc_add` | `(x, y)` | `qlat_utils.ama` |
| `ama_msc_mult` | `(x, y)` | `qlat_utils.ama` |
| `merge_description_dict` | `(d1, d2)` | `qlat_utils.ama` |
| `mk_ama_val` | `(val, source_specification, val_list, rel_acc_list, prob_list)` | `qlat_utils.ama` |

(sec-1-8)=
### 1.8 Jackknife and resampling analysis

Classical, super-, randomized, and unified `g_*` jackknife resampling estimators, blocking/index/state helpers, and MPI collective/distributed helpers; shared defaults live in `default_g_jk_kwargs`.

(cls-qlat-utils-jkkwargs)=
#### JkKwargs
- **Module:** `qlat_utils.jackknife_utils`
- **Constructor:** `JkKwargs(**kwargs)`
- **Base:** `qlat_utils.data.NewDictValues`
- **Purpose:** Context manager temporarily overriding entries of `default_g_jk_kwargs`.
- **Methods:** none (constructor only).

Defaults for the `@use_kwargs(default_g_jk_kwargs)` functions below are the initial values returned by `mk_g_jk_kwargs()`; the mutable shared dictionary also accepts `block_size`, `block_size_dict`, and `all_jk_idx_set` (absorbed by `**_kwargs` where not declared). Current values can be updated globally or scoped with `JkKwargs`.

| `default_g_jk_kwargs` key | Initial value (from `mk_g_jk_kwargs()`) |
|---|---|
| `jk_type` | `'rjk'` |
| `eps` | `1` |
| `n_rand_sample` | `1024` |
| `is_normalizing_rand_sample` | `False` |
| `is_apply_rand_sample_jk_idx_blocking_shift` | `True` |
| `is_hash_jk_idx` | `True` |
| `jk_idx_hash_size` | `1024` |
| `is_use_old_rand_alg` | `False` |
| `block_size` | `1` |
| `block_size_dict` | `{'job_tag': 1}` |
| `rng_state` | `RngState('rejk')` |
| `all_jk_idx` | `None` |
| `get_all_jk_idx` | `None` |
| `all_jk_idx_set` | `set()` |
| `is_sync_node` | `False` |
| `jk_blocking_func` | `jk_blocking_func_default` |

| Function | Signature | Module |
|---|---|---|
| `add_jk_idx` | `(arr)` | `qlat_utils.jackknife_utils` |
| `g_jk` | `(data_list, *, eps=1, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_avg` | `(jk_arr, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_avg_err` | `(jk_arr, **kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_avg_err_arr` | `(jk_arr, **kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_blocking_func` | `(i, jk_idx, *, jk_blocking_func=jk_blocking_func_default, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_err` | `(jk_arr, *, eps=1, jk_type='rjk', **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_sample_size` | `(job_tag, traj_list, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_jk_size` | `(*, jk_type='rjk', all_jk_idx=None, get_all_jk_idx=None, n_rand_sample=1024, is_hash_jk_idx=True, jk_idx_hash_size=1024, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_mk_jk` | `(data_list, jk_idx_list, *, avg=None, jk_type='rjk', all_jk_idx=None, get_all_jk_idx=None, n_rand_sample=1024, rng_state=RngState('rejk'), jk_blocking_func=jk_blocking_func_default, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, is_hash_jk_idx=True, jk_idx_hash_size=1024, eps=1, is_sync_node=False, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_mk_jk_distributed` | `(data_list, jk_idx_list, *, avg=None, jk_type='rjk', all_jk_idx=None, get_all_jk_idx=None, n_rand_sample=1024, rng_state=RngState('rejk'), jk_blocking_func=jk_blocking_func_default, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, is_hash_jk_idx=True, jk_idx_hash_size=1024, eps=1, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_mk_jk_sync_node` | `(data_list, jk_idx_list, *, avg=None, jk_type='rjk', all_jk_idx=None, get_all_jk_idx=None, n_rand_sample=1024, rng_state=RngState('rejk'), jk_blocking_func=jk_blocking_func_default, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, is_hash_jk_idx=True, jk_idx_hash_size=1024, eps=1, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_mk_jk_val` | `(rs_tag, val, err, *, jk_type='rjk', all_jk_idx=None, get_all_jk_idx=None, n_rand_sample=1024, rng_state=RngState('rejk'), is_hash_jk_idx=True, jk_idx_hash_size=1024, eps=1, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `g_rejk` | `(jk_list, jk_idx_list, *, jk_type='rjk', all_jk_idx=None, get_all_jk_idx=None, n_rand_sample=1024, rng_state=RngState('rejk'), jk_blocking_func=jk_blocking_func_default, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `get_collective_comm` | `(tag)` | `qlat_utils.jackknife_utils` |
| `get_distributed_avg` | `(comm, data_arr, n, avg=None)` | `qlat_utils.jackknife_utils` |
| `get_distributed_jk_input` | `(fname, comm, data_list, jk_idx_list)` | `qlat_utils.jackknife_utils` |
| `get_distributed_range` | `(total_size, id_node, num_node)` | `qlat_utils.jackknife_utils` |
| `get_gathered_jk_arr` | `(jk_local, comm, num_node)` | `qlat_utils.jackknife_utils` |
| `get_jk_rows` | `(fac_r_arr, data_diff, out=None)` | `qlat_utils.jackknife_utils` |
| `get_jk_state` | `(*, jk_type='rjk', eps=1, n_rand_sample=1024, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_hash_jk_idx=True, jk_idx_hash_size=1024, is_use_old_rand_alg=False, block_size=1, block_size_dict={'job_tag': 1}, **_kwargs)` | `qlat_utils.jackknife_utils` |
| `get_reduce_scattered_jk_arr` | `(partial_arr, comm, id_node, num_node, avg)` | `qlat_utils.jackknife_utils` |
| `is_mpi_dtype` | `(dtype)` | `qlat_utils.jackknife_utils` |
| `jackknife` | `(data_list, *, eps=1)` | `qlat_utils.jackknife_utils` |
| `jk_avg` | `(jk_arr)` | `qlat_utils.jackknife_utils` |
| `jk_avg_err` | `(jk_arr, *, eps=1, block_size=1)` | `qlat_utils.jackknife_utils` |
| `jk_blocking_func_default` | `(i, jk_idx, *, block_size=1, block_size_dict={'job_tag': 1}, all_jk_idx_set=set(), **_kwargs)` | `qlat_utils.jackknife_utils` |
| `jk_err` | `(jk_arr, *, eps=1, block_size=1)` | `qlat_utils.jackknife_utils` |
| `jk_transpose` | `(arr)` | `qlat_utils.jackknife_utils` |
| `jk_transpose_back` | `(arr)` | `qlat_utils.jackknife_utils` |
| `merge_jk_idx` | `(*jk_idx_list_list)` | `qlat_utils.jackknife_utils` |
| `mk_g_jk_kwargs` | `()` | `qlat_utils.jackknife_utils` |
| `mk_jk_blocking_func` | `(block_size=1, block_size_dict=None, all_jk_idx_set=None)` | `qlat_utils.jackknife_utils` |
| `mk_r_i_j_mat` | `(n_rand_sample, jk_idx_list, rng_state, *, jk_blocking_func, is_normalizing_rand_sample, is_apply_rand_sample_jk_idx_blocking_shift, is_use_old_rand_alg, i_range=None, jk_idx_list_for_count=None, garr_dict=None)` | `qlat_utils.jackknife_utils` |
| `rejk_list` | `(jk_list, jk_idx_list, all_jk_idx)` | `qlat_utils.jackknife_utils` |
| `reset_default_g_jk_kwargs` | `()` | `qlat_utils.jackknife_utils` |
| `rjackknife` | `(data_list, jk_idx_list, *, avg=None, rng_state=None, n_rand_sample=None, jk_blocking_func=None, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, eps=1, is_sync_node=False)` | `qlat_utils.jackknife_utils` |
| `rjackknife_distributed` | `(data_list, jk_idx_list, *, avg=None, rng_state=None, n_rand_sample=None, jk_blocking_func=None, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, eps=1)` | `qlat_utils.jackknife_utils` |
| `rjackknife_sync_node` | `(data_list, jk_idx_list, *, avg=None, rng_state=None, n_rand_sample=None, jk_blocking_func=None, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False, eps=1)` | `qlat_utils.jackknife_utils` |
| `rjk_avg` | `(jk_arr)` | `qlat_utils.jackknife_utils` |
| `rjk_avg_err` | `(rjk_list, eps=1)` | `qlat_utils.jackknife_utils` |
| `rjk_err` | `(jk_arr, eps=1)` | `qlat_utils.jackknife_utils` |
| `rjk_jk_list` | `(jk_list, jk_idx_list, n_rand_sample, rng_state, jk_blocking_func=None, is_normalizing_rand_sample=False, is_apply_rand_sample_jk_idx_blocking_shift=True, is_use_old_rand_alg=False)` | `qlat_utils.jackknife_utils` |
| `rjk_mk_jk_val` | `(rs_tag, val, err, *, n_rand_sample=None, rng_state=None, eps=1)` | `qlat_utils.jackknife_utils` |
| `set_jk_state` | `(state)` | `qlat_utils.jackknife_utils` |
| `sjackknife` | `(data_list, jk_idx_list, *, avg=None, is_hash_jk_idx=True, jk_idx_hash_size=None, rng_state=None, all_jk_idx=None, get_all_jk_idx=None, jk_blocking_func=None, eps=1)` | `qlat_utils.jackknife_utils` |
| `sjackknife_distributed` | `(data_list, jk_idx_list, *, avg=None, is_hash_jk_idx=True, jk_idx_hash_size=None, rng_state=None, all_jk_idx=None, get_all_jk_idx=None, jk_blocking_func=None, eps=1)` | `qlat_utils.jackknife_utils` |
| `sjackknife_sync_node` | `(data_list, jk_idx_list, *, avg=None, is_hash_jk_idx=True, jk_idx_hash_size=None, rng_state=None, all_jk_idx=None, get_all_jk_idx=None, jk_blocking_func=None, eps=1)` | `qlat_utils.jackknife_utils` |
| `sjk_avg` | `(jk_arr)` | `qlat_utils.jackknife_utils` |
| `sjk_avg_err` | `(jk_arr, *, eps=1)` | `qlat_utils.jackknife_utils` |
| `sjk_err` | `(jk_arr, *, eps=1)` | `qlat_utils.jackknife_utils` |
| `sjk_mk_jk_val` | `(rs_tag, val, err, *, is_hash_jk_idx=True, jk_idx_hash_size=None, rng_state=None, all_jk_idx=None, get_all_jk_idx=None, eps=1)` | `qlat_utils.jackknife_utils` |

(sec-1-9)=
### 1.9 Correlation-matrix fitting (`q_fit_corr`, `q_fit_corr_2`)

JAX/scipy workflows for fitting correlation matrices: synthetic data, objective construction, minimisation, jackknife fits, HMC sampling, and multiprocessing pools.

(cls-qlat-utils-hmcparams)=
#### HmcParams
- **Module:** `qlat_utils.q_fit_corr` *(module-only; not exported at package top level)*
- **Constructor:** `HmcParams(*, traj=0, tau=1.0, n_step=32, n_params=None, param_arr=None, hmc_mass_arr=None, hmc_mass_adaptive_rate=0.125, force_sqr_avg=None, delta_hh_history=None, temperature=1.0, rng=None)`
- **Base:** `object`
- **Purpose:** Container for HMC trajectory state (`traj`, `tau`, `n_step`, `param_arr`, masses, `temperature`, `rng`); `copy()` deep-copies it.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self)` | defined on this class |

(cls-qlat-utils-mppoolsingle)=
#### MpPoolSingle
- **Module:** `qlat_utils.q_fit_corr` *(module-only; not exported at package top level)*
- **Constructor:** `MpPoolSingle()`
- **Base:** `object`
- **Purpose:** Sequential multiprocessing-pool stand-in (`imap` returns a map, `close` is a no-op) used when `n_proc == 0`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `close` | `(self)` | defined on this class |
| `imap` | `(self, func, iterable)` | defined on this class |

`qlat_utils.q_fit_corr` and `qlat_utils.q_fit_corr_2` both define `build_corr_from_param_arr`, `mk_data_set`, and `mk_fcn` with different implementations and signatures; the three collisions are listed under both modules in the table below.

| Function | Signature | Module |
|---|---|---|
| `adaptive_minimize` † | `(fcn, step_size_list, n_step=10, max_total_steps=10000, *, param_arr)` | `qlat_utils.q_fit_corr` |
| `apply_energy_minimum` † | `(param_arr, energy_minimum_arr=None, free_energy_idx_arr=None)` | `qlat_utils.q_fit_corr` |
| `build_corr_from_param_arr` † | `(param_arr, *, n_ops, t_arr, t_start_arr=None, is_atw=False, atw_t_start_arr=None, atw_factor_arr=None)` | `qlat_utils.q_fit_corr` |
| `close_mp_pool` † | `(mp_pool)` | `qlat_utils.q_fit_corr` |
| `close_mp_pool_global` † | `()` | `qlat_utils.q_fit_corr` |
| `fit_energy_amplitude` † | `(jk_corr_data, *, t_start_data=0, t_start_fit=4, t_stop_fit=None, t_start_param=0, t_start_fcn=0, is_atw=False, atw_t_start_fcn=None, atw_factor=None, energy_minimum_arr=None, e_arr=None, c_arr=None, op_norm_fac=None, op_norm_fac_tslice_arr=None, free_energy_idx_arr=None, fixed_coef_energy_idx_arr=None, n_step_mini_avg=10, n_step_mini_jk=5, minimize_kwargs=None, r_amp=1e-06, diag_err_scale_factor=1.0, off_diag_err_scale_factor=1.0, rng_seed_list=None, mp_pool=None)` | `qlat_utils.q_fit_corr` |
| `get_mp_pool_global` † | `(n_proc=None)` | `qlat_utils.q_fit_corr` |
| `hmc_energy` † | `(param_arr, mom_arr, hmc_mass_arr, fcn)` | `qlat_utils.q_fit_corr` |
| `hmc_traj` † | `(fcn, hmc_params)` | `qlat_utils.q_fit_corr` |
| `jk_mini_task_in_fit_energy_amplitude` † | `(kwargs)` | `qlat_utils.q_fit_corr` |
| `minimize` † | `(fcn, n_step=10, step_size=0.01, *, param_arr)` | `qlat_utils.q_fit_corr` |
| `minimize_scipy` † | `(fcn, *, param_arr, fixed_param_mask=None, minimize_kwargs=None)` | `qlat_utils.q_fit_corr` |
| `mk_data_set` † | `(*, n_jk=10, n_ops=4, n_energies=4, t_size=4, sigma=0.1, rng=None)` | `qlat_utils.q_fit_corr` |
| `mk_fcn` † | `(corr_data, corr_data_sigma, t_start_arr, *, is_atw=False, atw_t_start_arr=None, atw_factor_arr=None, energy_minimum_arr=None, free_energy_idx_arr=None)` | `qlat_utils.q_fit_corr` |
| `mk_mp_pool` † | `(n_proc=None)` | `qlat_utils.q_fit_corr` |
| `mom_evolve` † | `(mom_arr, param_arr, fcn, dt)` | `qlat_utils.q_fit_corr` |
| `mp_initializer` † | `()` | `qlat_utils.q_fit_corr` |
| `param_evolve` † | `(param_arr, mom_arr, hmc_mass_arr, dt)` | `qlat_utils.q_fit_corr` |
| `sort_param_arr_free_energy` † | `(param_arr, n_ops, free_energy_idx_arr)` | `qlat_utils.q_fit_corr` |
| `apply_eig_maximum` † | `(param_arr, eig_maximum_arr=None, free_eig_idx_arr=None)` | `qlat_utils.q_fit_corr_2` |
| `build_corr_from_param_arr` † | `(param_arr, *, t_arr, n_ops, n_eigs=None, t_start_arr=None, t_size=None, atw_factor_arr=None, extra_state_sign_arr=None, extra_state_sign_t_start_arr=None)` | `qlat_utils.q_fit_corr_2` |
| `fit_eig_coef` † | `(jk_corr_data, *, t_arr, e_arr, t_start_arr=None, extra_state_sign_arr=None, extra_state_sign_t_start_arr=None, t_size=None, atw_factor_arr=None, eig_maximum_arr=None, c_arr=None, op_norm_fac_arr=None, op_norm_fac_tslice_arr=None, free_eig_idx_arr=None, fixed_coef_eig_idx_arr=None, n_step_mini_avg=10, n_step_mini_jk=5, minimize_kwargs=None, r_amp=0.001, diag_err_scale_factor=1.0, off_diag_err_scale_factor=1.0, rng_seed_list=None, mp_pool=None)` | `qlat_utils.q_fit_corr_2` |
| `jk_mini_task_in_fit_eig_coef` † | `(kwargs)` | `qlat_utils.q_fit_corr_2` |
| `mk_data_set` † | `(*, n_jk=10, n_ops=4, n_eigs=4, t_arr=None, t_start_arr=None, extra_state_sign_arr=None, extra_state_sign_t_start_arr=None, t_size=None, atw_factor_arr=None, sigma=0.1, rng=None)` | `qlat_utils.q_fit_corr_2` |
| `mk_fcn` † | `(corr_data, corr_data_sigma, t_arr, t_start_arr, *, extra_state_sign_arr=None, extra_state_sign_t_start_arr=None, t_size=None, atw_factor_arr=None, eig_maximum_arr=None, free_eig_idx_arr=None)` | `qlat_utils.q_fit_corr_2` |
| `sort_param_arr_free_eig` † | `(param_arr, n_ops, free_eig_idx_arr)` | `qlat_utils.q_fit_corr_2` |

(sec-1-10)=
### 1.10 HLT spectral reconstruction (`q_hlt_reconstruction`)

Hypercubic Laplacian Transform spectral-density reconstruction with parameter construction, summation/integration cost functions, constraints, and optimizers.

All functions in this group are module-only; the module is not star-imported by `qlat_utils/__init__.py`. Its `__all__` lists 13 names; the other 7 public definitions (`build_hlt_aa_const`, `build_hlt_aa_mat`, `build_hlt_f_vec`, `build_hlt_fc_vec`, `get_cov_term`, `mk_g_t_arr_optimization_fcn`, `mk_g_t_arr_optimization_fcn_via_sum`) are also public and listed below.

| Function | Signature | Module |
|---|---|---|
| `aa_from_g` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `aa_from_g_via_sum` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `build_hlt_aa_const` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `build_hlt_aa_mat` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `build_hlt_f_vec` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `build_hlt_fc_vec` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `delta_from_g` † | `(g_t_arr, t_arr, e_arr)` | `qlat_utils.q_hlt_reconstruction` |
| `get_cov_term` † | `(g_t_arr, cov)` | `qlat_utils.q_hlt_reconstruction` |
| `get_f_e_weight_log` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `mk_g_t_arr` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `mk_g_t_arr_optimization_fcn` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `mk_g_t_arr_optimization_fcn_via_sum` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `mk_g_t_arr_via_sum` † | `(params)` | `qlat_utils.q_hlt_reconstruction` |
| `mk_hlt_params` † | `()` | `qlat_utils.q_hlt_reconstruction` |
| `normalization_constraint` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `normalization_constraint_via_sum` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `ww_from_g` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `ww_from_g_via_sum` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `ww_from_g_wgrad` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |
| `ww_from_g_wgrad_via_sum` † | `(g_t_arr, params)` | `qlat_utils.q_hlt_reconstruction` |

(sec-1-11)=
### 1.11 Filesystem and path utilities

Path-string helpers, directory listing/query/creation/removal/rename/truncate operations (including MPI-synchronized variants), filesystem query-cache management, and directory-creation wrappers.

| Function | Signature | Module |
|---|---|---|
| `all_dirname_vec` | `(fn)` | `qlat_utils.cutils` |
| `basename` | `(fn)` | `qlat_utils.cutils` |
| `clear_all_caches` † | `()` | `qlat_utils.cutils` |
| `clear_is_directory_cache` | `()` | `qlat_utils.cutils` |
| `clear_mem_cache` | `()` | `qlat_utils.cutils` |
| `dirname` | `(fn)` | `qlat_utils.cutils` |
| `does_file_exist` | `(path)` | `qlat_utils.cutils` |
| `does_file_exist_cache` | `(path)` | `qlat_utils.cutils` |
| `does_file_exist_sync_node` | `(path)` | `qlat_utils.cutils` |
| `get_all_caches_info` | `()` | `qlat_utils.cutils` |
| `is_directory` | `(path)` | `qlat_utils.cutils` |
| `is_directory_cache` | `(path)` | `qlat_utils.cutils` |
| `is_directory_sync_node` | `(path)` | `qlat_utils.cutils` |
| `is_regular_file` | `(path)` | `qlat_utils.cutils` |
| `is_regular_file_cache` | `(path)` | `qlat_utils.cutils` |
| `is_regular_file_sync_node` | `(path)` | `qlat_utils.cutils` |
| `qls` | `(path, is_sort=True)` | `qlat_utils.cutils` |
| `qls_all` | `(path, is_folder_before_files=False, is_sort=True)` | `qlat_utils.cutils` |
| `qls_all_sync_node` | `(path, is_folder_before_files=False, is_sort=True)` | `qlat_utils.cutils` |
| `qls_sync_node` | `(path, is_sort=True)` | `qlat_utils.cutils` |
| `qmkdir` | `(path)` | `qlat_utils.cutils` |
| `qmkdir_info` | `(path)` | `qlat_utils.cutils` |
| `qmkdir_p` | `(path)` | `qlat_utils.cutils` |
| `qmkdir_p_info` | `(path)` | `qlat_utils.cutils` |
| `qmkdir_p_sync_node` | `(path)` | `qlat_utils.cutils` |
| `qmkdir_sync_node` | `(path)` | `qlat_utils.cutils` |
| `qremove` | `(path)` | `qlat_utils.cutils` |
| `qremove_all` | `(path)` | `qlat_utils.cutils` |
| `qremove_all_info` | `(path)` | `qlat_utils.cutils` |
| `qremove_all_sync_node` | `(path)` | `qlat_utils.cutils` |
| `qremove_info` | `(path)` | `qlat_utils.cutils` |
| `qremove_sync_node` | `(path)` | `qlat_utils.cutils` |
| `qrename` | `(old_path, new_path)` | `qlat_utils.cutils` |
| `qrename_info` | `(old_path, new_path)` | `qlat_utils.cutils` |
| `qtruncate` | `(path, offset=0)` | `qlat_utils.cutils` |
| `remove_entry_directory_cache` | `(path)` | `qlat_utils.cutils` |
| `remove_trailing_slashes` | `(fn)` | `qlat_utils.cutils` |
| `mk_dirs` | `(path)` | `qlat_utils.utils_io` |
| `mk_dirs_info` | `(path)` | `qlat_utils.utils_io` |
| `mk_file_dirs` | `(fn)` | `qlat_utils.utils_io` |
| `mk_file_dirs_info` | `(path)` | `qlat_utils.utils_io` |
| `qmkdirs` | `(path)` | `qlat_utils.utils_io` |
| `qmkdirs_info` | `(path)` | `qlat_utils.utils_io` |

(sec-1-12)=
### 1.12 QAR archives and virtual files

The QAR archive reader/writer (`QarFile`), virtual file abstraction (`QFile`), no-op `Gobble` helper, CRC-32, streaming/append/copy/touch/cat operations, QAR index building, and archive/folder creation/extraction.

(cls-qlat-utils-qfile)=
#### QFile
- **Module:** `qlat_utils.qar`
- **Constructor:** `QFile(*, ftype=None, path=None, mode=None, content=None, qfile=None, q_offset_start=0, q_offset_end=-1)` — *(source: `qar.pyx` `__init__` (keyword-only; runtime-verified))*
- **Base:** `object`
- **Purpose:** Virtual file object wrapping a disk file or in-memory string buffer, with read/write/seek/CRC-32 operations.
- **Notes:** Source declares all parameters keyword-only; runtime testing confirmed zero positional arguments are accepted. The installed Cython class docstring shows a stale positional-first rendering.

| Method | Signature | Origin/Notes |
|---|---|---|
| `close` | `(self)` | defined on this class |
| `compute_crc32` | `(self)` | defined on this class |
| `content` | `(self)` | defined on this class |
| `content_bytes` | `(self)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `eof` | `(self)` | defined on this class |
| `flush` | `(self)` | defined on this class |
| `getline` | `(self)` | defined on this class |
| `getlines` | `(self)` | defined on this class |
| `mode` | `(self)` | defined on this class |
| `null` | `(self)` | defined on this class |
| `path` | `(self)` | defined on this class |
| `qcat` | `(self)` | defined on this class |
| `qcat_bytes` | `(self)` | defined on this class |
| `remaining_size` | `(self)` | defined on this class |
| `seek_cur` | `(self, q_offset)` | defined on this class |
| `seek_end` | `(self, q_offset)` | defined on this class |
| `seek_set` | `(self, q_offset)` | defined on this class |
| `size` | `(self)` | defined on this class |
| `tell` | `(self)` | defined on this class |
| `write` | `(self, data)` | defined on this class |

(cls-qlat-utils-qarfile)=
#### QarFile
- **Module:** `qlat_utils.qar`
- **Constructor:** `QarFile(*, path=None, mode=None)` — *(source: `qar.pyx` `__init__` (keyword-only; runtime-verified))*
- **Base:** `object`
- **Purpose:** QAR archive reader/writer with index and entry read/write operations.
- **Notes:** Source declares all parameters keyword-only; runtime testing confirmed zero positional arguments are accepted.

| Method | Signature | Origin/Notes |
|---|---|---|
| `close` | `(self)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `flush` | `(self)` | defined on this class |
| `has` | `(self, fn)` | defined on this class |
| `has_regular_file` | `(self, fn)` | defined on this class |
| `index_size` | `(self)` | defined on this class |
| `index_size_saved` | `(self)` | defined on this class |
| `list` | `(self)` | defined on this class |
| `mode` | `(self)` | defined on this class |
| `null` | `(self)` | defined on this class |
| `path` | `(self)` | defined on this class |
| `read` | `(self, fn)` | defined on this class |
| `read_data` | `(self, fn)` | defined on this class |
| `read_data_bytes` | `(self, fn)` | defined on this class |
| `read_index` | `(self, qar_index_content)` | defined on this class |
| `read_info` | `(self, fn)` | defined on this class |
| `save_index` | `(self, max_diff=0)` | defined on this class |
| `show_index` | `(self)` | defined on this class |
| `verify_index` | `(self)` | defined on this class |
| `write` | `(self, fn, info, data, *, skip_if_exist=False)` | defined on this class |

(cls-qlat-utils-gobble)=
#### Gobble
- **Module:** `qlat_utils.qar`
- **Constructor:** `Gobble()`
- **Base:** `object`
- **Purpose:** Truthy no-op object returned on non-root MPI nodes; attribute access and calls return itself.
- **Methods:** none (constructor only).

| Function | Signature | Module |
|---|---|---|
| `check_all_files_crc32_info` | `(path)` | `qlat_utils.qar` |
| `clean_up_qfile_map` | `()` | `qlat_utils.qar` |
| `compute_crc32` | `(path)` | `qlat_utils.qar` |
| `does_file_exist_qar` | `(path)` | `qlat_utils.qar` |
| `does_file_exist_qar_sync_node` | `(path)` | `qlat_utils.qar` |
| `does_regular_file_exist_qar` | `(path)` | `qlat_utils.qar` |
| `does_regular_file_exist_qar_sync_node` | `(path)` | `qlat_utils.qar` |
| `get_qar_multi_vol_max_size` | `()` | `qlat_utils.qar` |
| `list_qar` | `(path_qar)` | `qlat_utils.qar` |
| `open_qar` | `(path, mode)` | `qlat_utils.qar` |
| `open_qar_info` | `(*args, **kwargs)` | `qlat_utils.qar` |
| `open_qfile` | `(path, mode)` | `qlat_utils.qar` |
| `open_qfile_str` | `(path, mode, content=None)` | `qlat_utils.qar` |
| `properly_truncate_qar_file` | `(path)` | `qlat_utils.qar` |
| `qappend` | `(path, content)` | `qlat_utils.qar` |
| `qappend_info` | `(path, content)` | `qlat_utils.qar` |
| `qar_build_index` | `(path_qar)` | `qlat_utils.qar` |
| `qar_build_index_info` | `(path_qar)` | `qlat_utils.qar` |
| `qar_create` | `(path_qar, path_folder, *, is_remove_folder_after=False)` | `qlat_utils.qar` |
| `qar_create_info` | `(path_qar, path_folder, *, is_remove_folder_after=False)` | `qlat_utils.qar` |
| `qar_create_sync_node` | `(path_qar, path_folder, *, is_remove_folder_after=False)` | `qlat_utils.qar` |
| `qar_extract` | `(path_qar, path_folder, *, is_remove_qar_after=False)` | `qlat_utils.qar` |
| `qar_extract_info` | `(path_qar, path_folder, *, is_remove_qar_after=False)` | `qlat_utils.qar` |
| `qar_extract_sync_node` | `(path_qar, path_folder, *, is_remove_qar_after=False)` | `qlat_utils.qar` |
| `qcat` | `(path)` | `qlat_utils.qar` |
| `qcat_bytes` | `(path)` | `qlat_utils.qar` |
| `qcat_bytes_sync_node` | `(path)` | `qlat_utils.qar` |
| `qcat_sync_node` | `(path)` | `qlat_utils.qar` |
| `qcopy_file` | `(path_src, path_dst)` | `qlat_utils.qar` |
| `qcopy_file_info` | `(path_src, path_dst)` | `qlat_utils.qar` |
| `qcopy_file_sync_node` | `(path_src, path_dst)` | `qlat_utils.qar` |
| `qload_datatable` | `(path, is_par=False)` | `qlat_utils.qar` |
| `qload_datatable_sync_node` | `(path, is_par=False)` | `qlat_utils.qar` |
| `qtouch` | `(path, content=None)` | `qlat_utils.qar` |
| `qtouch_info` | `(path, content=None)` | `qlat_utils.qar` |
| `set_qar_multi_vol_max_size` | `(size=None)` | `qlat_utils.qar` |
| `show_all_qfile` | `()` | `qlat_utils.qar` |

(sec-1-13)=
### 1.13 LatData containers and lattice-data I/O

Single-class `LatData` container for the six `DataType` storage values (`DataType.ComplexD` default, `DataType.RealD`, `DataType.ComplexF`, `DataType.RealF`, `DataType.Long`, `DataType.Int`) with named dimensions and string labels, NumPy/buffer conversion, MPI collectives, `.lat` serialization and load/save helpers.  Python arithmetic operators and `set_zero()` are removed; use the writable zero-copy `np.asarray(ld)` view (the `to_numpy()` copy is not for in-place work).  `dtype=` accepts a `DataType` singleton only (or `None` where optional); `LatData.dtype` returns a `DataType`, while `to_numpy().dtype` and `np.asarray(ld).dtype` remain `np.dtype`.  `DataType` is defined in `qlat_utils.types` (§1.4).  Module-level data objects `DEFAULT_DTYPE` (`DataType.ComplexD`) and `SUPPORTED_DTYPES` (tuple of the six `DataType` singletons) are exported from `qlat_utils.lat_data`.  The old typed shims (`LatDataRealF`/`LatDataInt`/`LatDataLong`) and typed factories/loaders are removed; `ElemType*` remain Field/Selected element-type descriptors and are not `DataType` values.  Python `qnorm()` always returns float for all six dtypes (approximate-only double accumulator; former exact integer qnorm is a feature loss).  `LatData.bcast()`/`glb_sum_in_place()` return self and `glb_sum()` returns a copy; the copying `glb_sum` leaves its receiver and any shared aliases unchanged (C++ `collective_glb_sum_core` deep-assigns `LatData work; work = ld;`), and the new `TestGlbSumLatData.test_glb_sum_method_preserves_source` covers all six dtypes at 1 and 2 ranks; C++ `bcast(LatData&, Int)`/`glb_sum_in_place(LatData&)` return `Int` (0 on success, failures throw tagged exceptions) and `glb_sum(const LatData&)` returns a new `LatData`.  The Cython preflight before `bcast`/collective `load` uses the public `mpi_auto_error` helper (local path/dtype/root errors priority 4, receiver live-view `BufferError` priority 3; highest priority wins, ties lowest rank, all ranks raise the selected mapped error; old local-status helpers removed).  In C++ the storage is the element-tagged `LatDataT<T>` container (old concrete `LatData*` structs removed), the type-erased handle is `struct API LatData` with public `data`/`dtype` fields (old `dtype()` accessor removed; Python `.dtype` property remains), the minimal installed `lat-data.h` includes `complex.h`, `data-type.h` and `type-traits.h` directly, declares the public static factory `LatData::from_info(const LatInfo&, const DataType)` (defined in `lib/lat-data-any.cpp`), and installed `lat-data-func.h` keeps the declarations plus the 5 open-`VecS`/3 complex-factor header templates with no public constants, status/error enums or exception structs (closed helpers including `get_data_const`, 5 `LatDataT` members and 3 `LatData::as_typed`/`from_typed` definitions in private `lib/lat-data-templates-impl.h`, explicit instantiations in `lib/lat-data-templates.cpp`; 5 non-template `LatDim` helpers `API` in `lib/lat-data.cpp`; no shim).  The canonical `encode_payload`/`decode_payload` codec is private hidden `qlat::detail` code (declarations only in non-installed `lib/lat-data-internal.h`, definitions in `lib/lat-data-any.cpp`), used by `.lat`/MPI and C++ `cast`, with no installed-header/`everything.pxd` declaration.  `DataView` is the non-owning runtime-typed public-field struct (eight fields including `format`; no accessors or mutators/kernels; host-accessible `Cpu`/`Both`/`Uvm` visibility, with other memory types raising `ValueError: DataView: memory type must be Cpu, Both or Uvm; got ...`); raw-byte `get_data(const DataView&)`/`get_data_const(const DataView&)` return `Vector<Char>`/`ConstVector<Char>` declared in `utils.h` and defined out-of-line in `lib/utils.cpp`, C++-only.  `data-type.h` adds the C++-only `None = 0` sentinel before the 15 valid values, includes `complex.h`/`type-traits.h`/`types.h` (for the `IsBasicDataType` mappings), plus `<cstdint>`/`<string>`/`<type_traits>`, defines the six full `IsBasicLatDataType` specializations and 15 canonical `IsBasicFieldType` specializations (primaries in `type-traits.h`; `value=true`, matching `dtype`, `is_complex` true only for `ComplexD`/`ComplexF`, `ElementaryType = typename IsBasicDataType<...>::ElementaryType`, `get_type_name()` equal to the member name; unsupported types get `value=false`/`dtype=DataType::None`/`ElementaryType=IsBasicDataType<M>::ElementaryType`, so `char` maps to `Char`, and `IsBasicLatDataType<DataType::None>` is invalid template syntax because `None` is an enum value; qlat adds the compatibility-only `ManyMagneticMoments` (`projection.h`) and `RngState` (`field-rng.h`) specializations, neither of the 15 canonical tags and neither exposed through the Python type-erased Field registry), and declares dtype helpers (`is_valid_dtype`, `dtype_is_complex`, `dtype_is_integer`, `dtype_name`, `dtype_from_name` returning `DataType` with unknown/`"None"` -> `None`, `can_cast`) in namespace `qlat`. The old `is_supported_element_by_lat_data<T>()`/`data_type_from_element<T>()` helpers are removed (no aliases).  `type-traits.h` owns `QLAT_ENABLE_IF`/`QLAT_ENABLE_IF_ND` and the seven generic primary trait structs (`IsBasicDataType`, `IsDataValueType`, `IsDataVectorType`, `IsGetDataType`, `IsDataContainerType`, `IsBasicLatDataType`, `IsBasicFieldType`; specializations in their original headers, with `IsBasicLatDataType`'s six in `data-type.h`), while `IsDataContainerType` (the former `GetBasicDataType`, removed with no alias) has primary `value=false`/`ElementaryType`/`get_type_name()` and ten qlat wrapper specializations with conditional `value` from `IsBasicDataType` (`GaugeFieldT` -> `ColorMatrixT`, `Propagator4dT` -> `WilsonMatrixT`; unsupported-inner wrappers are false); the installed qlat-level `qlat/qlat/include/qlat/type-traits.h` owns the `IsMpiDataType` primary, with five specializations/helpers in `qlat/mpi.h`.  `qlat::is_same`/`qlat::is_same_v` are removed: use `std::is_same_v` directly (152 direct uses; value-only on NVCC).  `LatDataT` is guarded at its class head with `QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)` (second defaulted bool class parameter; in-class `static_assert` retained; layout unchanged; default uses mangle as `LatDataT<T, true>`); the 29 element helpers and 14 split helpers are unguarded plain templates; the 8 LatDataT-related `QLAT_ENABLE_IF_ND` uses are all in the impl (5 member + 3 complex-factor definitions); full rebuild required.  Public C++ errors are standard tagged exceptions (`std::invalid_argument`/`std::runtime_error`, `"<PythonExceptionName>: "` prefixes) mapped/stripped by `qlat_latdata_handler`; old public error structs/enums are removed; `check_consistency(const LatInfo&, DataType)` returns an empty string or the raw first metadata error.  Read-only accessors return `ConstVector` (`get_elems_const`, `lat_data_get_const`, the 19 `get_data_const` overloads; `Vector::as_const()` returns `ConstVector` and `Array::as_const()` returns the new `ConstArray`, one-way; the public containers are guarded derived classes over unguarded generic bases, with 10 `IsDataVectorType` specializations including `ConstVector`/`ConstArray` and no new `get_data`/`get_data_const` overloads); mutable `get_data`/write paths remain `Vector`.  Pickle v1 is the 4-tuple `("v1", dtype_member_name, dims, data)`: `data` is an owning, explicit little-endian, C-order `np.ndarray` of shape `tuple(dim sizes)` for non-empty objects (0-d for a scalar) and `None` for every empty/huge-empty shape; there are no payload/CRC, format or dict fields. `__setstate__` validates the exact 4-tuple, version `"v1"`, dtype member name, dims and the exact ndarray allowlist atomically; old dictionary/`v1`-bytes, 5-element, typed-class, unversioned and canonical-NumPy-string states are rejected (`ValueError`; `TypeError` for a non-tuple/old dict or list state).  Cython allocates through the public `LatData::from_info` factory and fills through transient NumPy views with `np.copyto(..., casting="no")`; the private `_any_from_info_and_payload`/`_zero_payload` helpers and all Cython codec/`zlib` calls are removed.  See `docs/qlat-utils/qlat_lat_data.md` and `docs/contents/latdata-migration.md`.


(cls-qlat-utils-latdata)=
#### LatData
- **Module:** `qlat_utils.lat_data`
- **Constructor:** `LatData(*, dtype=None)` — *(source: `lat_data.pyx` `__cinit__`/`__init__`)*
- **Base:** `object`
- **Purpose:** Single-class lattice data container with a `DataType` storage selector (default `DataType.ComplexD`; `DataType.RealD`, `DataType.ComplexF`, `DataType.RealF`, `DataType.Long`, `DataType.Int`), named dimensions, string labels and shape-`()` scalar / empty / regular shapes (no unshaped state, no `is_shaped`).  `dtype`/`shape` are read-only `DataType`/`tuple` properties; `dtype=` accepts `DataType` values only (or `None` where optional), and `DataType.from_str`/`DataType.from_numpy` convert external strings/NumPy dtypes.  `repr(ld)` is `LatData(dtype=DataType.<member>, shape=...)`; `to_numpy().dtype`/`np.asarray(ld).dtype` stay `np.dtype`.  `.lat` files are readable; pickle v1 stores a member-name `dtype`, and old pickles (including canonical-NumPy-string v1) are rejected.
- **Attributes:** `dtype` (getset descriptor), `shape` (getset descriptor), `view_count` (getset descriptor)

| Method | Signature | Origin/Notes |
|---|---|---|
| `astype` | `(self, dtype, *, casting='same_kind')` | defined on this class; always returns a new object |
| `bcast` | `(self, root=0)` | defined on this class |
| `copy` | `(self, is_copying_data=True)` | defined on this class |
| `dim_idx` | `(self, dim, idx)` | defined on this class |
| `dim_indices` | `(self, dim, is_filling_default=False)` | defined on this class |
| `dim_name` | `(self, dim)` | defined on this class |
| `dim_names` | `(self)` | defined on this class |
| `dim_size` | `(self, dim)` | defined on this class |
| `dim_sizes` | `(self)` | defined on this class |
| `from_list` | `(self, val, *, dtype=None)` | defined on this class |
| `from_numpy` | `(self, val, dim_names=None, *, dtype=None)` | defined on this class |
| `glb_sum` | `(self)` | defined on this class |
| `glb_sum_in_place` | `(self)` | defined on this class |
| `info` | `(self, dim=None)` | defined on this class |
| `is_complex` | `(self)` | defined on this class |
| `is_empty` | `(self)` | defined on this class |
| `is_match` | `(self, other)` | defined on this class |
| `is_scalar` | `(self)` | defined on this class |
| `load` | `(self, path, *, dtype=None)` | defined on this class; collective |
| `load_node` | `(self, path, *, dtype=None)` | defined on this class; local |
| `load_str` | `(self, content, *, dtype=None)` | defined on this class |
| `ndim` | `(self)` | defined on this class |
| `qnorm` | `(self)` | defined on this class |
| `release_buffer` | `(self, buf)` | defined on this class |
| `save` | `(self, path)` | defined on this class |
| `save_node` | `(self, path)` | defined on this class |
| `save_str` | `(self)` | defined on this class |
| `set_dim_name` | `(self, dim, name, indices=None)` | defined on this class |
| `set_dim_sizes` | `(self, dim_sizes, *, dtype=None)` | defined on this class |
| `set_info` | `(self, info_list, *, dtype=None)` | defined on this class |
| `show` | `(self)` | defined on this class |
| `to_list` | `(self)` | defined on this class |
| `to_numpy` | `(self)` | defined on this class |

There are no separate Python typed `LatData` classes: the removed
`LatDataRealF`/`LatDataInt`/`LatDataLong` names are not shims, and the old
`is_complex=`/typed-factory/typed-loader Python APIs are gone.  Use the single
`LatData` class with a `DataType` value; the C++ element-tagged `LatDataT<T>`
containers are internal to C++/Cython and are not Python classes.

Python `LatData` has no `set_zero()` and no arithmetic operators (`+`, `-`,
`*`, unary `-`/`+`, or in-place `+=`/`-=`/`*=`); `__array_ufunc__ = None` and
the Cython `__getbuffer__` buffer protocol remain, while `__array_priority__`
and `__pos__` are removed.
Use the writable zero-copy view `view = np.asarray(ld)` for `view[...] = 0`,
`view += np.asarray(other)`, `view -= np.asarray(other)`, `view *= factor`,
and `view[...] = -view` for complex-safe negation, releasing the view before
structural changes. The view is NumPy arithmetic: check
`ld1.dtype == ld2.dtype` and `ld1.is_match(ld2)` explicitly, expect NumPy
broadcasting/casting/overflow rules and `np.ndarray` results (not `LatData`
or metadata propagation), and note that `to_numpy()` is an owning copy.
`qnorm()`, `show()`, `@=` and the metadata/file/collective methods remain.

| Function | Signature | Module |
|---|---|---|
| `load_lat_data` | `(path, *, dtype=None)` | `qlat_utils.lat_data` |
| `mk_lat_data` | `(info_list, *, dtype=None)` | `qlat_utils.lat_data` |

(sec-1-14)=
### 1.14 JSON serialization and persistent file I/O

NumPy/numeric-aware JSON encoders/decoders and persistent helpers for saving/loading bytes, JSON, and pickles plus SHA-256 hashing.

(cls-qlat-utils-extendedencoder)=
#### ExtendedEncoder
- **Module:** `qlat_utils.json`
- **Constructor:** `ExtendedEncoder(*, skipkeys=False, ensure_ascii=True, check_circular=True, allow_nan=True, sort_keys=False, indent=None, separators=None, default=None)`
- **Base:** `json.encoder.JSONEncoder`
- **Purpose:** JSON encoder base class that dispatches values to `encode_<type>` methods and tags the result with `__extended_json_type__`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `default` | `(self, obj)` | defined on this class |
| `encode` | `(self, o)` | inherited from json.encoder.JSONEncoder |
| `iterencode` | `(self, o, _one_shot=False)` | inherited from json.encoder.JSONEncoder |

(cls-qlat-utils-extendeddecoder)=
#### ExtendedDecoder
- **Module:** `qlat_utils.json`
- **Constructor:** `ExtendedDecoder(**kwargs)`
- **Base:** `json.decoder.JSONDecoder`
- **Purpose:** JSON decoder base class that dispatches `__extended_json_type__` objects to `decode_<type>` methods via `object_hook`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `decode` | `(self, s)` | inherited from json.decoder.JSONDecoder; internal `_w` default omitted |
| `object_hook` | `(self, obj)` | defined on this class |
| `raw_decode` | `(self, s, idx=0)` | inherited from json.decoder.JSONDecoder |

(cls-qlat-utils-qlatencoder)=
#### QlatEncoder
- **Module:** `qlat_utils.json`
- **Constructor:** `QlatEncoder(*, skipkeys=False, ensure_ascii=True, check_circular=True, allow_nan=True, sort_keys=False, indent=None, separators=None, default=None)`
- **Base:** `qlat_utils.json.ExtendedEncoder`
- **Purpose:** Extended JSON encoder with `encode_*` methods for complex, NumPy scalar/array, `Coordinate`/`CoordinateD`, and `range`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `default` | `(self, obj)` | inherited from `ExtendedEncoder` |
| `encode` | `(self, o)` | inherited from json.encoder.JSONEncoder |
| `encode_Coordinate` | `(self, obj)` | defined on this class |
| `encode_CoordinateD` | `(self, obj)` | defined on this class |
| `encode_complex` | `(self, c)` | defined on this class |
| `encode_complex128` | `(self, c)` | defined on this class |
| `encode_complex64` | `(self, c)` | defined on this class |
| `encode_float32` | `(self, f)` | defined on this class |
| `encode_int32` | `(self, i)` | defined on this class |
| `encode_int64` | `(self, i)` | defined on this class |
| `encode_ndarray` | `(self, arr)` | defined on this class |
| `encode_range` | `(self, r)` | defined on this class |
| `iterencode` | `(self, o, _one_shot=False)` | inherited from json.encoder.JSONEncoder |

(cls-qlat-utils-qlatdecoder)=
#### QlatDecoder
- **Module:** `qlat_utils.json`
- **Constructor:** `QlatDecoder(**kwargs)`
- **Base:** `qlat_utils.json.ExtendedDecoder`
- **Purpose:** Extended JSON decoder with `decode_*` methods for complex, NumPy scalar/array, `Coordinate`/`CoordinateD`, and `range`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `decode` | `(self, s)` | inherited from json.decoder.JSONDecoder; internal `_w` default omitted |
| `decode_Coordinate` | `(self, obj)` | defined on this class |
| `decode_CoordinateD` | `(self, obj)` | defined on this class |
| `decode_complex` | `(self, obj)` | defined on this class |
| `decode_complex128` | `(self, obj)` | defined on this class |
| `decode_complex64` | `(self, obj)` | defined on this class |
| `decode_float32` | `(self, obj)` | defined on this class |
| `decode_int32` | `(self, obj)` | defined on this class |
| `decode_int64` | `(self, obj)` | defined on this class |
| `decode_ndarray` | `(self, obj)` | defined on this class |
| `decode_range` | `(self, obj)` | defined on this class |
| `object_hook` | `(self, obj)` | inherited from `ExtendedDecoder` |
| `raw_decode` | `(self, s, idx=0)` | inherited from json.decoder.JSONDecoder |

| Function | Signature | Module |
|---|---|---|
| `json_dumps` | `(obj, *, indent=2)` | `qlat_utils.json` |
| `json_loads` | `(s)` | `qlat_utils.json` |
| `hash_sha256` | `(s)` | `qlat_utils.utils_io` |
| `load_bytes` | `(path, default_value=None, *, is_sync_node=True)` | `qlat_utils.utils_io` |
| `load_json_obj` | `(path, default_value=None, *, is_sync_node=True)` | `qlat_utils.utils_io` |
| `load_pickle_obj` | `(path, default_value=None, *, is_sync_node=True)` | `qlat_utils.utils_io` |
| `save_bytes` | `(obj_str, path, *, is_sync_node=True)` | `qlat_utils.utils_io` |
| `save_json_obj` | `(obj, path, *, indent=2, is_sync_node=True)` | `qlat_utils.utils_io` |
| `save_pickle_obj` | `(obj, path, *, is_sync_node=True)` | `qlat_utils.utils_io` |

(sec-1-15)=
### 1.15 Caches and memoization

Hierarchical in-memory `Cache` tree, fixed-capacity `LRUCache`, and persistent memoization decorators (`cache_call`, `pickle_cache`, `pickle_cache_call`).

(cls-qlat-utils-cache)=
#### Cache
- **Module:** `qlat_utils.cache`
- **Constructor:** `Cache(*keys)`
- **Base:** `dict`
- **Purpose:** Nested `dict` node of the process-wide hierarchical in-memory cache; `cache_keys` records its path from the root.
- **Attributes:** `cache_keys` (`tuple[str, ...]`)
- **Notes:** Defines no public methods of its own; the 11 non-underscore methods below are inherited from `dict`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `clear` | `(self, /)` | inherited from dict |
| `copy` | `(self, /)` | inherited from dict |
| `fromkeys` | `(iterable, value=None, /)` | inherited from dict |
| `get` | `(self, key, default=None, /)` | inherited from dict |
| `items` | `(self, /)` | inherited from dict |
| `keys` | `(self, /)` | inherited from dict |
| `pop` | `—` | inherited from dict; C descriptor, no inspectable signature (documented `pop(key[, default])`) |
| `popitem` | `(self, /)` | inherited from dict |
| `setdefault` | `(self, key, default=None, /)` | inherited from dict |
| `update` | `—` | inherited from dict; C descriptor, no inspectable signature (documented `update([E, ]**F)`) |
| `values` | `(self, /)` | inherited from dict |

(cls-qlat-utils-lrucache)=
#### LRUCache
- **Module:** `qlat_utils.lru_cache`
- **Constructor:** `LRUCache(capacity: int)`
- **Base:** `object`
- **Purpose:** Fixed-capacity least-recently-used cache; public methods are `get`/`clear` and mapping access is through dunders.
- **Attributes:** `cache` (`OrderedDict`), `capacity` (`int`)
- **Notes:** `__getitem__`, `__setitem__`, and `__contains__` provide mapping access and are dunder methods excluded from the table.

| Method | Signature | Origin/Notes |
|---|---|---|
| `clear` | `(self)` | defined on this class |
| `get` | `(self, key, default=None)` | defined on this class |

The shared root cache is the non-callable module attribute `qlat_utils.cache.cache` (also top-level `qlat_utils.cache`, a `Cache` instance). `clear_all_caches` here is `qlat_utils.cache.clear_all_caches`, which cleans the Python cache tree and then calls the C++ clearer; the distinct module-only `qlat_utils.cutils.clear_all_caches` appears in the filesystem group.

| Function | Signature | Module |
|---|---|---|
| `clean_cache` | `(ca=cache)` | `qlat_utils.cache` |
| `clear_all_caches` | `()` | `qlat_utils.cache` |
| `list_cache` | `(ca=cache)` | `qlat_utils.cache` |
| `mk_cache` | `(*keys, ca=cache)` | `qlat_utils.cache` |
| `rm_cache` | `(*keys, ca=cache)` | `qlat_utils.cache` |
| `show_cache_keys` | `(keys)` | `qlat_utils.cache` |
| `cache_call` | `(*, maxsize=128, get_state=None, is_hash_args=True, path=None, is_sync_node=True, cache=None)` | `qlat_utils.utils_io` |
| `pickle_cache` | `(path, is_sync_node=True)` | `qlat_utils.utils_io` |
| `pickle_cache_call` | `(func, path, *, is_sync_node=True)` | `qlat_utils.utils_io` |

(sec-1-16)=
### 1.16 Plotting and data-table utilities (`qplot`)

Data-table read/write/display helpers and the gnuplot/LaTeX plotting pipeline (`plot_save`, `plot_view`, makefiles/plotfiles) plus module-only build helpers.

All `qplot` functions whose names are in `qplot.__all__` are exported at package top level (11 names: 8 functions plus the 3 data names `gnuplot_png_density`, `gnuplot_plotfile_header`, `plot_save_display_width`). The 14 public helper functions marked † are module-only. `qlat_utils.qplot.mk_file_dirs` and `qlat_utils.qplot.qremove_all` are distinct from the same-named top-level functions in `utils_io`/`cutils` listed in the filesystem group.

| Function | Signature | Module |
|---|---|---|
| `azip` | `(vec, *vecs)` | `qlat_utils.qplot` |
| `check_fn` † | `(fn)` | `qlat_utils.qplot` |
| `display_img` | `(fn, *, width=None)` | `qlat_utils.qplot` |
| `get_plot_name` † | `(fn)` | `qlat_utils.qplot` |
| `load_datatable` | `(fn)` | `qlat_utils.qplot` |
| `mk_file_dirs` † | `(fn)` | `qlat_utils.qplot` |
| `mk_makefile` † | `(fn=None)` | `qlat_utils.qplot` |
| `mk_plotfile` † | `(plot_cmds, plot_lines)` | `qlat_utils.qplot` |
| `mk_pyplot_folder` † | `(path=None)` | `qlat_utils.qplot` |
| `mk_tmp_dir` † | `()` | `qlat_utils.qplot` |
| `plot_save` | `(fn=None, dts=None, cmds=None, lines=None, *, is_run_make=True, is_display=False, is_verbose=False, display_width=None)` | `qlat_utils.qplot` |
| `plot_view` | `(fn=None, dts=None, cmds=None, lines=None, *, is_verbose=False, display_width=None)` | `qlat_utils.qplot` |
| `populate_pyplot_folder` † | `(path, *, fn=None, dict_datatable=None, plot_cmds=None, plot_lines=None)` | `qlat_utils.qplot` |
| `qremove_all` † | `(path)` | `qlat_utils.qplot` |
| `read_datatable` | `(lines)` | `qlat_utils.qplot` |
| `read_number` † | `(s)` | `qlat_utils.qplot` |
| `read_vector` † | `(line)` | `qlat_utils.qplot` |
| `save_datatable` | `(arr, fn, *, is_directory_exist=False)` | `qlat_utils.qplot` |
| `show_datatable` | `(arr, *, is_return_list_of_string=False)` | `qlat_utils.qplot` |
| `show_number` † | `(x)` | `qlat_utils.qplot` |
| `show_vector` † | `(vec)` | `qlat_utils.qplot` |
| `touch_file` † | `(fn, content='', *, is_directory_exist=False)` | `qlat_utils.qplot` |

(sec-1-17)=
### 1.17 Environment, CLI parsing, testing, and miscellaneous utilities

Environment-variable and `sys.argv` parsing, script/test helpers, log-JSON verification, module/file import, lazy call, chunk splitting, and caller-name utility.

| Function | Signature | Module |
|---|---|---|
| `check_log_json` | `(script_file, *, json_results=None, check_eps=1e-05)` | `qlat_utils.utils` |
| `get_all_arg_list` | `(option, default=None, *, argv=None, is_removing_from_argv=False)` | `qlat_utils.utils` |
| `get_arg` | `(option, default=None, *, argv=None, is_removing_from_argv=False)` | `qlat_utils.utils` |
| `get_arg_list` | `(option, *, argv=None, is_removing_from_argv=False)` | `qlat_utils.utils` |
| `get_chunk_list` | `(total_list, *, chunk_size=None, chunk_number=None, rng_state=None)` | `qlat_utils.utils` |
| `get_fname` | `()` | `qlat_utils.utils` |
| `get_option` | `(option, *, argv=None, is_removing_from_argv=False)` | `qlat_utils.utils` |
| `getenv` | `(*names, default=None)` | `qlat_utils.utils` |
| `import_file` | `(module_name, file_path)` | `qlat_utils.utils` |
| `is_test` | `()` | `qlat_utils.utils` |
| `json_results_append` | `(*args, json_results=None)` | `qlat_utils.utils` |
| `lazy_call` | `(f, *args, **kwargs)` | `qlat_utils.utils` |

(sec-1-18)=
### 1.18 Top-level non-callable public data (not counted in function/class totals)

These 25 public names are data objects (configuration dictionaries, type tuples, constants, and module state) rather than functions or classes; they are listed for completeness and are not included in the callable/class counts below. The grouped tables for `default_timer_kwargs`, `default_show_val_kwargs`, and `default_g_jk_kwargs` appear in their respective groups.

| Name | Runtime type | Description |
|---|---|---|
| `alpha_qed` | `builtins.float` | Fine-structure constant (1 / 137.035999084) |
| `cache` | `qlat_utils.cache.Cache` | `qlat_utils.cache.Cache`; root of the hierarchical Python cache |
| `complex_types` | `builtins.tuple` | tuple of complex scalar types (Python/NumPy) |
| `DEFAULT_DTYPE` | `qlat_utils.types.DataType` | `DataType.ComplexD` singleton, the default LatData dtype (`qlat_utils.lat_data.DEFAULT_DTYPE`) |
| `default_g_jk_kwargs` | `builtins.dict` | dict; mutable defaults for the `g_*` jackknife API |
| `default_show_val_kwargs` | `builtins.dict` | dict; mutable defaults for `show_val`/`show_val_err` |
| `default_timer_kwargs` | `builtins.dict` | dict; defaults for the `timer` decorator |
| `epsilon_array` | `numpy.ndarray` | ndarray; 4-D epsilon tensor |
| `float_types` | `builtins.tuple` | tuple of float scalar types (Python/NumPy) |
| `fminv_gev` | `builtins.float` | Conversion factor: hbar*c / (1 fm * 1 GeV) (`0.197326979`) |
| `global_json_results` | `builtins.list` | list; default target of `json_results_append` |
| `gnuplot_plotfile_header` | `builtins.list` | list; gnuplot terminal header lines |
| `gnuplot_png_density` | `builtins.int` | int; `500` (PNG density) |
| `int_types` | `builtins.tuple` | tuple of integer scalar types (Python/NumPy) |
| `is_test_state` | `builtins.bool` | bool; tracks `is_test()` state |
| `jk_blocking_traj_shift_arr` | `numpy.ndarray` | ndarray; precomputed blocking shifts for jackknife i-samples |
| `mp_pool_context` | `multiprocessing.context.ForkContext` | multiprocessing context (`fork` where available) |
| `number_types` | `builtins.tuple` | tuple; real_types + complex_types |
| `plot_save_display_width` | `builtins.NoneType` | None (default); mutable plot display width |
| `pool_function` | `builtins.NoneType` | None (default); temporary global function slot for `parallel_map` |
| `q_num_mp_processes` | `builtins.NoneType` | None (default); cached multiprocessing process count |
| `q_verbose_parallel_map` | `builtins.NoneType` | None (default); cached parallel-map verbosity |
| `real_types` | `builtins.tuple` | tuple of real scalar types (Python/NumPy) |
| `set_display_method_obj` | `qlat_utils.utils_io.SetDisplayMethod` | `qlat_utils.utils_io.SetDisplayMethod` instance |
| `SUPPORTED_DTYPES` | `builtins.tuple` | tuple of the six `DataType` singletons in order: `DataType.ComplexD`, `DataType.RealD`, `DataType.ComplexF`, `DataType.RealF`, `DataType.Long`, `DataType.Int` (`qlat_utils.lat_data.SUPPORTED_DTYPES`) |

(pkg-qlat)=
## 2. qlat

**Scope and source of truth.** This section inventories the public Python
interface of the installed `qlat` package (version 1.22, Python 3.14.10 in
`result-py-local`): public functions, classes and public class methods.
Function and method signatures come from runtime `inspect.signature()` on the
installed package (the Cython modules are built with `binding=True,
embedsignature=True`); all 372 qlat-owned functions and their public methods are inspectable.
Constructor signatures for Cython classes come from the workspace source
`__init__`/`__cinit__` (authoritative for parameter names, keyword-only
markers and defaults), and those for pure-Python classes from
`inspect.signature()`. Cython parameter annotations and `not None`
constraints are omitted from the constructor signatures so that they read as
normal Python signatures. Object-repr defaults are normalized
(`<class 'qlat_utils.types.ElemTypeComplexD'>` is shown as
`ElemTypeComplexD`, and a `TimerNone` instance default as `TimerNone()`).
Module-only APIs are included.

**Notation.** `q.<name>` denotes a name exported at the `qlat` package top
level (`import qlat as q`). `qlat.<module>.<name>` denotes a module-only name
that is defined in a public submodule but not re-exported at top level (module-only function rows also carry `†`). The
`Module` column gives the defining module. Method signatures omit the
receiver (`self`). Private/dunder methods (including operators such as
`__mul__`, `__imatmul__`, `__getitem__` and the buffer protocol) and
properties/attributes are outside the method tables; class constructors are
shown as the class signature.

**Deduplication and re-exports.** `qlat` starts with `from qlat_utils import *`.
All 378 intended public `qlat_utils` callables (45 classes + 333 functions)
are importable from `qlat` as the same objects. Those APIs are documented
once in Section 1 (`qlat_utils`) and are **not** repeated here; they are not
counted in the qlat counts below. Three names collide because `qlat` defines
its own attribute with the same name:

| Name | `qlat` object | `qlat_utils` object | Difference |
|---|---|---|---|
| `q` | class `qlat.selected_points_io.q` (module-local namespace helper) | class `qlat_utils.parallel.q` (module-local namespace helper) | Different internal helper classes; neither is public API, and `qlat.q` is excluded from this inventory. |
| `c` | module `qlat.c` — package API aggregator / extension loader (`__all__` has 203 names) | module `qlat_utils.c` — core-package native loader/aggregator (its API is documented in Section 1 (`qlat_utils`)) | Different modules. |
| `utils_io` | compiled module `qlat.utils_io` — lock management, shutdown, time limits (`check_stop`, `check_time_limit`, `obtain_lock`, `qquit`, `release_lock`; see section 2.16) | pure-Python module `qlat_utils.utils_io` — file/JSON/pickle I/O helpers (documented in Section 1 (`qlat_utils`)) | Different modules with unrelated APIs. |

All other `qlat_utils` top-level names (including the non-callable
configuration/data names) are the same objects as in `qlat`. The imported
non-Qlattice callables `OrderedDict` and `pformat` and third-party modules
that leak through star imports are excluded.

**Other exclusions.** The internal module-local `class q` namespace helpers
throughout the source tree are excluded. CLI/template helpers (`__main__`,
`tempita`) are not part of the installed Python API. Operators/dunders are
excluded from method tables (the inversion operator `inverter * prop_src` is
mentioned in the inverter class purposes because it is the primary call
form).

(sec-2-1)=
### 2.1 Lattice geometry

`Geometry` and helpers that describe the 4-D lattice decomposition across MPI nodes, coordinate mapping and halo/even-odd partitioning.

(cls-qlat-geometry)=
#### Geometry

- **Constructor:** `Geometry(*args)` (`__init__` in `qlat/qlat/geometry.pyx`). Accepted forms: `Geometry()`; `Geometry(total_site)`; `Geometry(id_node, size_node, node_site)`; `Geometry(coor_node, size_node, node_site)`.
- **Module:** `qlat.geometry`
- **Inheritance:** none (base is `object`)
- **Purpose:** Describes the decomposition of a 4-D lattice across MPI nodes, including local site dimensions, halo expansion and even/odd partitioning; provides coordinate mapping and site queries.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `coordinate_from_index` | `(index)` | — |
| `coordinate_g_from_l` | `(xl)` | — |
| `coordinate_l_from_g` | `(xg)` | — |
| `copy` | `(is_copying_data=True)` | — |
| `g_coordinate_from_index` | `(index)` | — |
| `index_from_coordinate` | `(xl)` | — |
| `index_from_g_coordinate` | `(xg)` | — |
| `init_from_coor_node_site` | `(coor_node, size_node, node_site)` | — |
| `init_from_id_node_site` | `(id_node, size_node, node_site)` | — |
| `init_from_total_site` | `(total_site)` | — |
| `is_local` | `(xl)` | — |
| `is_local_xg` | `(xg)` | — |
| `show` | `()` | — |
| `xg_arr` | `()` | — |

| Function | Signature | Module |
|---|---|---|
| `q.geo_eo` | `(geo, eo=0)` | `qlat.geometry` |
| `q.geo_resize` | `(geo, expansion_left=None, expansion_right=None)` | `qlat.geometry` |

(sec-2-2)=
### 2.2 Field type hierarchy, generic classes and domain aliases

Base field containers, the three top-level generic handles (`Field`, `SelectedField`, `SelectedPoints`), their base classes, and the domain alias subclasses that fix an element dtype and/or multiplicity. The old generated 18-name `Field{T}`/`SelectedField{T}`/`SelectedPoints{T}` module families, the `.pyx.in` templates and the 18 `set_field_f_f_*` helpers are removed.

`qlat.Field`, `qlat.SelectedField` and `qlat.SelectedPoints` are **type-erased generic
classes**, not factory functions, and are the only public classes in
`qlat.field_types`, `qlat.selected_field_types` and
`qlat.selected_points_types`. Each wraps a non-template C++ handle and a
canonical `ElemType`/`DataType` tag; `_canonicalize_ctype` accepts an `ElemType`
class/alias (`Int64t`/`Int32t`/`Int8t` canonicalize to `Long`/`Int`/`Char`), a
`DataType` singleton, a name string (`"RealD"`, `"float64"`, `"CD"`, …) or a
NumPy dtype, and raises `TypeError` for `None`. The generic classes keep public
`.fsel`/`.psel` metadata synchronized with the typed implementation and delegate
operations dynamically. There are no concrete per-element classes, no templated
Cython field classes and no code that reads the three legacy registries:
`field_type_dict`, `selected_field_type_dict` and `selected_points_type_dict`
are empty `{}` compatibility containers (the `qlat.field_type_dict` module still
exports the `field_ctypes_*` dispatch lists).

**Domain alias subclasses** (each fixes `dtype` and validates `multiplicity`):

| Alias | Module | Base | Fixed `dtype` | Multiplicity |
|---|---|---|---|---|
| `GaugeField` | `qlat.qcd` | `Field` | `ElemTypeColorMatrix` | 4 |
| `GaugeTransform` | `qlat.qcd` | `Field` | `ElemTypeColorMatrix` | 1 |
| `GaugeMomentum` | `qlat.hmc` | `Field` | `ElemTypeColorMatrix` | 4 |
| `Prop` | `qlat.propagator` | `Field` | `ElemTypeWilsonMatrix` | 1 |
| `SelProp` | `qlat.propagator` | `SelectedField` | `ElemTypeWilsonMatrix` | 1 |
| `PselProp` | `qlat.propagator` | `SelectedPoints` | `ElemTypeWilsonMatrix` | 1 |
| `SpinProp` | `qlat.propagator` | `Field` | `ElemTypeSpinMatrix` | 1 |
| `FermionField4d` | `qlat.propagator` | `Field` | `ElemTypeWilsonVector` | 1 |
| `CommMarks` | `qlat.field_utils` | `Field` | `ElemTypeChar` | default 0 |

The C++ `FieldRank`/`FieldIndex` names remain aliases of `FieldM` and are not
Python classes.

(cls-qlat-field)=
#### Field
- **Module:** `qlat.field_types`
- **Constructor:** `Field(dtype=None, *args, ctype=None, geo=None, multiplicity=None)` — generic type-erased handle. `ctype` is a legacy synonym for `dtype`. Accepted forms include `Field()`; `Field(RealD)`; `Field(dtype=RealD)`; `Field(dtype=RealD, geo=geo, multiplicity=1)`; `Field(RealD, geo, multiplicity)`; `Field(ctype=RealD, geo=geo, multiplicity=1)`. `geo` omitted leaves the field uninitialized until `init_from_geo`/`init`.
- **Base:** `qlat.field_base.FieldBase`
- **Purpose:** Generic lattice field over every site, backed by the non-template C++ `Field` handle; `.geo` remains a detached copy. The dtype is a runtime property (`ElemType`/`DataType`), so no per-element subclass exists.
- **Methods:** all 47 public methods of `FieldBase` (table below) are inherited. `SelectedField`/`SelectedPoints` can be scattered into it with `@=`; `Field @= Field` calls the C++ `assign_field(Field&, const Field&)` (`FieldT::operator=`), preserving an initialized destination's geometry/halo and multiplicity when the source geometry fits inside it (an uninitialized destination adopts the source geometry). Global reductions return the generic `SelectedPoints` with the matching dtype; `swap_sp_cast` requires a generic `SelectedPoints` with `ElemTypeChar`; `qnorm_field()` returns a generic `Field` with `RealD` dtype.

(cls-qlat-selectedfield)=
#### SelectedField
- **Module:** `qlat.selected_field_types`
- **Constructor:** `SelectedField(dtype=None, *args, ctype=None, fsel=None, multiplicity=None)` — generic type-erased handle; aliases canonicalize. Accepted forms include `SelectedField(dtype=RealD)`; `SelectedField(RealD)`; `SelectedField(dtype=RealD, fsel=fsel, multiplicity=1)`; `SelectedField(RealD, fsel, multiplicity)`; and with `multiplicity == 0` stores `fsel` without allocating field storage.
- **Base:** `qlat.field_base.SelectedFieldBase`
- **Purpose:** Generic field defined only on the sites selected by a `FieldSelection`, with synchronized public `.fsel` metadata.
- **Methods:** all 36 public methods of `SelectedFieldBase` (table below) are inherited. `.copy(is_copying_data=False)` provides fresh zeroed data and an independent `fsel` copy; `.copy(True)` deep-copies data. `to_numpy()`/`from_numpy(arr)` are restored base methods; `swap_sp_cast` swaps with a generic Char-dtype `SelectedPoints`; `qnorm_field()` returns a generic `SelectedField`. `SelProp` is the WilsonMatrix/multiplicity-1 alias.

(cls-qlat-selectedpoints)=
#### SelectedPoints
- **Module:** `qlat.selected_points_types`
- **Constructor:** `SelectedPoints(dtype=None, *args, ctype=None, psel=_UNSET, multiplicity=_UNSET, n_points=_UNSET, points_dist_type=_UNSET, is_reverse=False)` — generic type-erased handle; aliases canonicalize. Accepted forms include `SelectedPoints(dtype=RealD)`; `SelectedPoints(RealD)`; `SelectedPoints(dtype=RealD, psel=psel, multiplicity=1)`; `SelectedPoints(RealD, psel, multiplicity)`; `SelectedPoints(RealD, n_points, multiplicity, "g")`; `SelectedPoints(RealD, None)`; and the shuffle forms `SelectedPoints(RealD, sp, ssp)`, `SelectedPoints(RealD, sp, ssp, is_reverse)` and `SelectedPoints(RealD, sf, ssp)`. `points_dist_type` is one of `g`/`f`/`l`/`r`/`o`; `ssp` is a `SelectedShufflePlan`.
- **Base:** `qlat.field_base.SelectedPointsBase`
- **Purpose:** Generic data stored at selected lattice points, with synchronized public `.psel` metadata; an integer positional `psel` is interpreted as `n_points` and requires `points_dist_type`.
- **Methods:** all 28 public methods of `SelectedPointsBase` (table below) are inherited. `init_from_sp_ssp(sp, ssp=None, is_reverse=False)` and `init_from_sf_ssp(sf, ssp)` are public initializers used by the shuffle constructor forms; `to_numpy()`/`from_numpy(arr)` are restored base methods; `.copy(is_copying_data=False)` provides fresh zeroed data and an independent `psel` copy; `.copy(True)` deep-copies data. `PselProp` is the WilsonMatrix/multiplicity-1 alias.

(cls-qlat-fieldbase)=
#### FieldBase

- **Constructor:** `FieldBase()` (implicit no-argument constructor; `qlat/qlat/field_base.pyx` has no explicit `__init__`).
- **Module:** `qlat.field_base`
- **Inheritance:** none (base is `object`)
- **Purpose:** Base class of lattice fields defined on every site of a `Geometry`; shared by the generic `Field` handle and all element dtypes.
- **Methods:** All 47 public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `as_field` | `(ctype=ElemTypeComplexD)` | — |
| `cast_from` | `(other)` | — |
| `copy` | `(is_copying_data=True)` | — |
| `crc32` | `()` | — |
| `double_from_float` | `(ff)` | — |
| `float_from_double` | `(f)` | — |
| `from_field` | `(f)` | — |
| `get_data_sig` | `(rng)` | — |
| `get_elem` | `(idx, m=0)` | — |
| `get_elem_xg` | `(xg_arr, m)` | — |
| `get_elems` | `(idx)` | — |
| `get_elems_xg` | `(xg_arr)` | — |
| `glb_max` | `()` | — |
| `glb_min` | `()` | — |
| `glb_sum` | `()` | — |
| `glb_sum_tslice` | `(*, t_dir=3)` | — |
| `init_from_geo` | `(geo=None, multiplicity=0)` | — |
| `load_64` | `(path, *args, **kwargs)` | — |
| `load_direct` | `(path, *args, **kwargs)` | — |
| `load_double` | `(path, *args, **kwargs)` | — |
| `load_double_from_float` | `(path, *args, **kwargs)` | — |
| `mview` | `()` | — |
| `qnorm` | `()` | — |
| `qnorm_field` | `()` | — |
| `read_direct` | `(fn, new_size_node=None)` | — |
| `read_sfr_direct` | `(sfr, fn)` | — |
| `release_buffer` | `(buf)` | — |
| `save_64` | `(path, *args, **kwargs)` | — |
| `save_direct` | `(path, *args, **kwargs)` | — |
| `save_double` | `(path, *args, **kwargs)` | — |
| `save_float_from_double` | `(path, *args, **kwargs)` | — |
| `set_elem` | `(idx, m, val)` | — |
| `set_elem_xg` | `(xg_arr, m, val)` | — |
| `set_elems` | `(idx, val)` | — |
| `set_elems_xg` | `(xg_arr, val)` | — |
| `set_m` | `(f1, m, m1)` | — |
| `set_rand` | `(rng, upper=1.0, lower=0.0)` | — |
| `set_rand_g` | `(rng, center=0.0, sigma=1.0)` | — |
| `set_unit` | `(coef=1.0)` | — |
| `set_zero` | `()` | — |
| `shift` | `(shift=None, is_reflect=False)` | — |
| `swap` | `(f1)` | — |
| `swap_cast` | `(f1)` | — |
| `swap_sp_cast` | `(f1, geo=None)` | — |
| `to_from_endianness` | `(tag)` | — |
| `write_direct` | `(fn, new_size_node=None)` | — |
| `write_sfw_direct` | `(sfw, fn, *, skip_if_exist=False)` | — |

(cls-qlat-selectedfieldbase)=
#### SelectedFieldBase

- **Constructor:** `SelectedFieldBase()` (implicit no-argument constructor; `qlat/qlat/field_base.pyx` has no explicit `__init__`).
- **Module:** `qlat.field_base`
- **Inheritance:** none (base is `object`)
- **Purpose:** Base class of field handles stored only on the sites selected by a `FieldSelection`; shared by the generic `SelectedField` handle and all element dtypes.
- **Methods:** All 36 public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `cast_from` | `(other)` | — |
| `copy` | `(is_copying_data=True)` | — |
| `double_from_float` | `(ff)` | — |
| `float_from_double` | `(f)` | — |
| `from_numpy` | `(arr)` | — |
| `get_data_sig` | `(rng)` | — |
| `get_elem` | `(idx, m=0)` | — |
| `get_elems` | `(idx)` | — |
| `glb_sum_tslice` | `(*, t_dir=3)` | — |
| `init_from_fsel` | `(fsel=None, multiplicity=0)` | — |
| `load_64` | `(path, *args, **kwargs)` | — |
| `load_direct` | `(path, *args, **kwargs)` | — |
| `load_double` | `(path, *args, **kwargs)` | — |
| `load_double_from_float` | `(path, *args, **kwargs)` | — |
| `qnorm` | `()` | — |
| `qnorm_field` | `()` | — |
| `read_direct` | `(fn)` | — |
| `read_sfr_direct` | `(sfr, fn)` | — |
| `release_buffer` | `(buf)` | — |
| `save_64` | `(path, *args, **kwargs)` | — |
| `save_direct` | `(path, *args, **kwargs)` | — |
| `save_double` | `(path, *args, **kwargs)` | — |
| `save_float_from_double` | `(path, *args, **kwargs)` | — |
| `set_elem` | `(idx, m, val)` | — |
| `set_elems` | `(idx, val)` | — |
| `set_rand` | `(rng, upper=1.0, lower=0.0)` | — |
| `set_rand_g` | `(rng, center=0.0, sigma=1.0)` | — |
| `set_zero` | `()` | — |
| `shift` | `(shift=None, is_reflect=False)` | — |
| `swap` | `(f1)` | — |
| `swap_cast` | `(f1)` | — |
| `swap_sp_cast` | `(f1, geo=None)` | — |
| `to_from_endianness` | `(tag)` | — |
| `to_numpy` | `()` | — |
| `write_direct` | `(fn)` | — |
| `write_sfw_direct` | `(sfw, fn, *, skip_if_exist=False)` | — |

(cls-qlat-selectedpointsbase)=
#### SelectedPointsBase

- **Constructor:** `SelectedPointsBase()` (implicit no-argument constructor; `qlat/qlat/field_base.pyx` has no explicit `__init__`).
- **Module:** `qlat.field_base`
- **Inheritance:** none (base is `object`)
- **Purpose:** Base class of field handles stored at selected lattice points (`PointsSelection`); shared by the generic `SelectedPoints` handle and all element dtypes.
- **Methods:** All 28 public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `bcast` | `(root=0)` | — |
| `cast_from` | `(other)` | — |
| `copy` | `(is_copying_data=True)` | — |
| `from_lat_data` | `(ld)` | — |
| `from_numpy` | `(arr)` | — |
| `get_data_sig` | `(rng)` | — |
| `get_elem` | `(idx, m=0)` | — |
| `get_elems` | `(idx)` | — |
| `init_from_n_points` | `(n_points, multiplicity, points_dist_type)` | — |
| `init_from_psel` | `(psel, multiplicity=0)` | — |
| `init_from_sf_ssp` | `(sf, ssp)` | — |
| `init_from_sp_ssp` | `(sp, ssp=None, is_reverse=False)` | — |
| `load` | `(path, is_sync_node=True)` | — |
| `load_str` | `(content, is_sync_node=True)` | — |
| `qnorm` | `()` | — |
| `qnorm_field` | `()` | — |
| `release_buffer` | `(buf)` | — |
| `save` | `(path, is_sync_node=True)` | — |
| `save_str` | `(is_sync_node=True)` | — |
| `set_elem` | `(idx, m, val)` | — |
| `set_elems` | `(idx, val)` | — |
| `set_rand` | `(rng, upper=1.0, lower=0.0)` | — |
| `set_rand_g` | `(rng, center=0.0, sigma=1.0)` | — |
| `set_zero` | `()` | — |
| `swap` | `(f1)` | — |
| `swap_cast` | `(f1)` | — |
| `to_lat_data` | `()` | — |
| `to_numpy` | `()` | — |

**Field/selected type dictionaries.** `qlat.field_type_dict` exports the three
legacy dictionaries (`field_type_dict`, `selected_field_type_dict`,
`selected_points_type_dict`) as empty `{}` containers, plus the category lists
`field_ctypes_complex`, `field_ctypes_double`, `field_ctypes_float`,
`field_ctypes_long` and `field_ctypes_char` (with the internal
`field_ctypes_complex_f`/`complex_or_complex_f`/`double_or_float` unions). There
are no generated concrete classes and no `qlat.field_types.*` assignment helpers.

(sec-2-3)=
### 2.3 Field selection, shifting, expansion and communication

Selecting lattice sites and points, shifting and shuffling fields, and building communication plans for halo expansion and refresh.

(cls-qlat-fieldselection)=
#### FieldSelection

- **Constructor:** `FieldSelection(*args)` (`__init__` in `qlat/qlat/field_selection.pyx`). Accepted forms: `FieldSelection()`; `FieldSelection(geo, 0)` (select all points); `FieldSelection(geo, -1)` (no points selected); `FieldSelection(geo)` (same as rank -1); `FieldSelection(psel)`; `FieldSelection(psel, geo)`.
- **Module:** `qlat.field_selection`
- **Inheritance:** none (base is `object`)
- **Purpose:** Selection of a subset of lattice sites, stored as per-site ranks (`f_rank`); constructed from a `Geometry` or a `PointsSelection`.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `add_fsel` | `(fsel)` | — |
| `add_psel` | `(psel, rank_psel=1125899906842624)` | — |
| `coordinate_from_idx` | `(idx)` | — |
| `copy` | `()` | — |
| `idx_from_coordinate` | `(xg)` | — |
| `init_from_geo` | `(geo, rank=-1)` | — |
| `init_from_psel` | `(psel, geo=None, rank_psel=1125899906842624)` | — |
| `intersect` | `(fsel)` | — |
| `intersect_with` | `(fsel)` | — |
| `is_containing` | `(sel_small)` | — |
| `is_containing_fsel` | `(fsel_small)` | — |
| `is_containing_psel` | `(psel_small)` | — |
| `load` | `(path)` | — |
| `release_buffer` | `(buf)` | — |
| `save` | `(path)` | — |
| `set_empty` | `(geo)` | — |
| `set_rand` | `(total_site, n_per_tslice, rs)` | — |
| `set_rand_psel` | `(total_site, n_per_tslice, rs, psel=None)` | — |
| `set_uniform` | `(geo, val=0)` | — |
| `to_psel` | `()` | — |
| `to_psel_local` | `()` | — |
| `update` | `()` | — |

(cls-qlat-pointsselection)=
#### PointsSelection

- **Constructor:** `PointsSelection(*args)` (`__init__` in `qlat/qlat/field_selection.pyx`). Accepted forms: `PointsSelection()`; `PointsSelection(total_site)`; `PointsSelection(total_site, xg_arr)`; `PointsSelection(total_site, xg_list)`; `PointsSelection(total_site, xg)`; `PointsSelection(total_site, n_points)`; `PointsSelection(total_site, xg_arr, points_dist_type)`; `PointsSelection(geo)` (full selection, type `f`); `PointsSelection(fsel)` (type `l`); `PointsSelection(fsel, ssp)`; `PointsSelection(psel)`; `PointsSelection(psel, ssp)`; `PointsSelection(psel, ssp, is_reverse)`.
- **Module:** `qlat.field_selection`
- **Inheritance:** none (base is `object`)
- **Purpose:** Selection of lattice points with a distribution type (`g`, `f`, `l`, `r`, `o`); constructed from a `Geometry`, `FieldSelection` or another `PointsSelection`.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `bcast` | `(root=0)` | — |
| `bcast_via_ld` | `(root=0)` | — |
| `coordinate_from_idx` | `(idx)` | — |
| `copy` | `()` | — |
| `from_lat_data` | `(ld)` | — |
| `hash_sha256` | `()` | — |
| `init_from_fsel` | `(fsel, ssp=None)` | — |
| `init_from_geo` | `(geo)` | — |
| `init_from_psel` | `(psel, ssp=None, is_reverse=False)` | — |
| `init_from_total_site` | `(total_site, xg_arr=None, points_dist_type=None)` | — |
| `intersect` | `(fsel)` | — |
| `is_containing` | `(sel_small)` | — |
| `is_containing_fsel` | `(fsel_small)` | — |
| `is_containing_psel` | `(psel_small)` | — |
| `load` | `(path, geo=None, *, is_sync_node=True)` | — |
| `load_str` | `(content)` | — |
| `release_buffer` | `(buf)` | — |
| `save` | `(path, *, is_sync_node=True)` | — |
| `save_str` | `()` | — |
| `set_rand` | `(total_site, n_points, rs)` | — |
| `swap` | `(other)` | — |
| `swap_sp_cast` | `(other, total_site)` | — |
| `to_lat_data` | `()` | — |

(cls-qlat-selectedshuffleplan)=
#### SelectedShufflePlan

- **Constructor:** `SelectedShufflePlan(*args)` (`__init__` in `qlat/qlat/field_selection.pyx`). Accepted forms: `SelectedShufflePlan()`; `SelectedShufflePlan("l_from_g", psel_src, root)`; `SelectedShufflePlan("l_from_g", psel_src_list, root_list)`; `SelectedShufflePlan("g_from_l", psel_src, root, geo)`; `SelectedShufflePlan("g_from_l", psel_src_list, root_list, geo_src_list)`; `SelectedShufflePlan("r_from_l", psel_src, geo, rs)`; `SelectedShufflePlan("r_from_l", psel_src_list, geo_src_list, rs)`; `SelectedShufflePlan("dist_r_from_l", psel_src, geo, rs, id_node_list)`; `SelectedShufflePlan("t_slice_from_l", psel_src_list, geo_src_list)`; `SelectedShufflePlan("dist_t_slice_from_l", psel_src, geo, num_field)`.
- **Module:** `qlat.field_selection`
- **Inheritance:** none (base is `object`)
- **Purpose:** Plan for redistributing selected points and selected fields across MPI nodes/distributions (`l_from_g`, `g_from_l`, `r_from_l`, `dist_r_from_l`, `t_slice_from_l`, ...).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `init_from_psel_dist_r_from_l` | `(psel_src, geo_src, rs, id_node_list=None)` | — |
| `init_from_psel_g_from_l` | `(psel_src, root, geo_src)` | — |
| `init_from_psel_l_from_g` | `(psel_src, root)` | — |
| `init_from_psel_list_dist_t_slice_from_l` | `(psel_src, geo, num_field)` | — |
| `init_from_psel_list_g_from_l` | `(psel_src_list, root_list, geo_src_list)` | — |
| `init_from_psel_list_l_from_g` | `(psel_src_list, root_list)` | — |
| `init_from_psel_list_r_from_l` | `(psel_src_list, geo_src_list, rs)` | — |
| `init_from_psel_list_t_slice_from_l` | `(psel_src_list, geo_src_list)` | — |
| `init_from_psel_r_from_l` | `(psel_src, geo_src, rs)` | — |
| `shuffle` | `(sp_src, *, is_reverse=False)` | — |
| `shuffle_list` | `(sp_src_list, *, is_reverse=False)` | — |
| `shuffle_sp` | `(cls, src, *, is_reverse=False)` | — |
| `shuffle_sp_list` | `(cls, src_list, *, is_reverse=False)` | — |

(cls-qlat-commmarks)=
#### CommMarks

- **Constructor:** `CommMarks(geo=None, multiplicity=0)` (`__init__` in `qlat/qlat/field_utils.pyx`).
- **Module:** `qlat.field_utils`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** `Field` marks used to build a `CommPlan` for field halo expansion (`set_marks_field_all`, `make_field_expand_comm_plan`).
- **Methods:** No public methods are defined on `CommMarks`; all 47 public methods are inherited unchanged from the generic `Field`/`FieldBase` (see the class block and `FieldBase` table).

(cls-qlat-commplan)=
#### CommPlan

- **Constructor:** `CommPlan()` (implicit no-argument constructor; `qlat/qlat/field_utils.pyx` has no explicit `__init__`).
- **Module:** `qlat.field_utils`
- **Inheritance:** none (base is `object`)
- **Purpose:** Communication plan for field expansion/refresh, created by `make_field_expand_comm_plan`.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(is_copying_data=True)` | — |

| Function | Signature | Module |
|---|---|---|
| `qlat.field_selection.get_psel_single` † | `(total_site, xg=None)` | `qlat.field_selection` |
| `q.get_psel_tslice` | `(total_site, *, t_dir=3)` | `qlat.field_selection` |
| `q.is_matching_fsel` | `(fsel1, fsel2)` | `qlat.field_selection` |
| `q.mk_xg_field` | `(geo)` | `qlat.field_selection` |
| `q.field_char_shift` | `(f, shift)` | `qlat.field_utils` |
| `q.field_shift` | `(f, shift)` | `qlat.field_utils` |
| `q.make_field_expand_comm_plan` | `(comm_marks)` | `qlat.field_utils` |
| `q.mk_phase_field` | `(geo, lmom)` | `qlat.field_utils` |
| `qlat.field_utils.set_marks_field_all` † | `(comm_marks, geo, multiplicity, tag)` | `qlat.field_utils` |
| `q.shuffle_field` | `(f, new_size_node)` | `qlat.field_utils` |
| `q.shuffle_field_back` | `(f, f_list, new_size_node)` | `qlat.field_utils` |
| `q.shuffle_field_char` | `(f, new_size_node)` | `qlat.field_utils` |
| `q.shuffle_field_char_back` | `(fc, f_list, new_size_node)` | `qlat.field_utils` |
| `q.field_expanded` | `(f, expansion_left, expansion_right)` | `qlat.field_utils_utils` |
| `q.refresh_expanded` | `(field, comm_plan=None)` | `qlat.field_utils_utils` |
| `q.refresh_expanded_1` | `(field)` | `qlat.field_utils_utils` |
| `q.refresh_expanded_1_field` | `(field)` | `qlat.field_utils_utils` |
| `q.refresh_expanded_field` | `(field, comm_plan=None)` | `qlat.field_utils_utils` |

`refresh_expanded_field` and `refresh_expanded_1_field` are cqlat-compatible names for `refresh_expanded` and `refresh_expanded_1` (docstrings).

(sec-2-4)=
### 2.4 Field operations, FFT, analysis, truncation and double helpers

Field arithmetic/merge/split/accumulate helpers, Fourier-transform plans, field convolution/smearing/sphere-sum analysis, time-direction truncation and real-double helpers.

(cls-qlat-fastfouriertransform)=
#### FastFourierTransform

- **Constructor:** `FastFourierTransform(fft_infos, *, is_normalizing=False, mode_fft=1)` (`inspect.signature`).
- **Module:** `qlat.field_utils_utils`
- **Inheritance:** none (base is `object`)
- **Purpose:** Fourier-transform plan object created by `mk_fft`.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `()` | — |

| Function | Signature | Module |
|---|---|---|
| `q.field_convolution` | `(f1, f2, idx1=None, idx2=None, *, is_only_spatial=False)` | `qlat.field_analysis` |
| `q.field_smear` | `(field, radius, num_step=1, *, spatial_only=False)` | `qlat.field_analysis` |
| `q.field_smear_step` | `(field, coef, num_step=1)` | `qlat.field_analysis` |
| `q.field_smear_step_local` | `(field, coef, num_step=1)` | `qlat.field_analysis` |
| `q.mk_field_smear_mom_kernel` | `(total_site, radius)` | `qlat.field_analysis` |
| `q.mk_field_smear_mom_kernel_spatial` | `(total_site, radius)` | `qlat.field_analysis` |
| `q.mk_shift_xg_idx_arr` | `(total_site, xg_shift, geo=None)` | `qlat.field_analysis` |
| `q.mk_sphere_sum_mom_kernel` | `(total_site, radius, is_only_spatial)` | `qlat.field_analysis` |
| `q.sphere_sum_field` | `(field, radius, *, is_only_spatial=False)` | `qlat.field_analysis` |
| `q.acc_field_sfield` | `(f, f1)` | `qlat.field_base_utils` |
| `q.acc_field_spfield` | `(f, f1, geo=None, psel=None)` | `qlat.field_base_utils` |
| `q.field_check_key` | `(idx)` | `qlat.field_base_utils` |
| `q.get_mview_field` | `(field)` | `qlat.field_base_utils` |
| `q.glb_sum_tslice_long_sfield` | `(sp, f, t_dir=3)` | `qlat.field_base_utils` |
| `q.merge_fields` | `(f, fs)` | `qlat.field_base_utils` |
| `q.merge_fields_ms` | `(f, fms)` | `qlat.field_base_utils` |
| `q.mk_merged_fields_ms` | `(fms)` | `qlat.field_base_utils` |
| `q.set_add_sfield` | `(f_new, f)` | `qlat.field_base_utils` |
| `q.set_mul_double_sfield` | `(f, factor)` | `qlat.field_base_utils` |
| `q.split_fields` | `(fs, f)` | `qlat.field_base_utils` |
| `qlat.field_double.invert_double` † | `(field)` | `qlat.field_double` |
| `qlat.field_double.invert_double_field` † | `(field)` | `qlat.field_double` |
| `qlat.field_double.less_than_double` † | `(field, sf2, mask)` | `qlat.field_double` |
| `qlat.field_double.multiply_double` † | `(field, factor)` | `qlat.field_double` |
| `qlat.field_double.multiply_double_field` † | `(field, factor)` | `qlat.field_double` |
| `qlat.field_double.set_abs_from_complex` † | `(field, cf)` | `qlat.field_double` |
| `qlat.field_double.set_complex_from_double` † | `(field, sf)` | `qlat.field_double` |
| `qlat.field_double.set_double_from_complex` † | `(field, cf)` | `qlat.field_double` |
| `qlat.field_double.set_ratio_double` † | `(field, sf1, sf2)` | `qlat.field_double` |
| `q.gf_evolve_masked` | `(gf, gm, dt, mask)` | `qlat.field_truncation` |
| `q.gf_unitarize_masked` | `(gf, mask)` | `qlat.field_truncation` |
| `q.gm_evolve_fg_pure_gauge_masked` | `(gm, gf_init, ga, fg_dt, dt, mask)` | `qlat.field_truncation` |
| `q.mk_field_truncated` | `(field, *, t_start, t_end)` | `qlat.field_truncation` |
| `q.mk_gf_truncated` | `(gf, *, t_center, t_half, t_size_divisor=1)` | `qlat.field_truncation` |
| `q.mk_gf_truncated_evolve` | `(gf, *, t_center, t_left, t_right, t_pad, ga, rs, num_traj, n_step, md_time)` | `qlat.field_truncation` |
| `q.mk_gt_truncated` | `(gt, *, t_center, t_half, t_size_divisor=1)` | `qlat.field_truncation` |
| `q.mk_selected_points_truncated` | `(sp, *, idx_start, idx_end)` | `qlat.field_truncation` |
| `q.run_hmc_evolve_pure_gauge_masked` | `(gm, gf, ga, n_step, mask, md_time=1.0)` | `qlat.field_truncation` |
| `q.run_hmc_pure_gauge_masked` | `(gf, ga, traj, rs, mask, *, n_step=6, md_time=1.0)` | `qlat.field_truncation` |
| `q.sqrt_field_real_d` | `(f)` | `qlat.field_utils` |
| `q.sqrt_selected_field_real_d` | `(f)` | `qlat.field_utils` |
| `q.sqrt_selected_points_real_d` | `(f)` | `qlat.field_utils` |
| `q.merge_fields_ms_field` | `(f, fs, ms)` | `qlat.field_utils_utils` |
| `q.mk_fft` | `(is_forward, *, is_only_spatial=False, is_normalizing=False, mode_fft=1)` | `qlat.field_utils_utils` |
| `q.qnorm_field` | `(f)` | `qlat.field_utils_utils` |
| `q.sqrt_field` | `(f)` | `qlat.field_utils_utils` |

`merge_fields_ms_field` is the cqlat-compatible name for `Field._cc_merge_fields_ms` (docstring).

(sec-2-5)=
### 2.5 Field I/O

Shuffled binary field readers/writers, field-list management utilities and selected-point load/save helpers.

(cls-qlat-shuffledbitset)=
#### ShuffledBitSet

- **Constructor:** `ShuffledBitSet(fsel, new_size_node)` (`__init__` in `qlat/qlat/fields_io.pyx`).
- **Module:** `qlat.fields_io`
- **Inheritance:** none (base is `object`)
- **Purpose:** Shuffled bit-set built from a `FieldSelection` and `new_size_node`; used by shuffled field readers/writers via `get_cache_sbs`.
- **Methods:** No public methods.

(cls-qlat-shuffledfieldsreader)=
#### ShuffledFieldsReader

- **Constructor:** `ShuffledFieldsReader(path, new_size_node=None)` (`__init__` in `qlat/qlat/fields_io.pyx`).
- **Module:** `qlat.fields_io`
- **Inheritance:** none (base is `object`)
- **Purpose:** Reader for a directory of shuffled binary fields (`list`, `read`, `has`, `close`, ...).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `close` | `()` | — |
| `get_cache_sbs` | `(fsel)` | — |
| `has` | `(fn)` | — |
| `has_duplicates` | `()` | — |
| `is_sparse_field` | `(fn)` | — |
| `list` | `()` | — |
| `new_size_node` | `()` | — |
| `path` | `()` | — |
| `read` | `(fn, obj)` | — |
| `read_as_char` | `(fn)` | — |

(cls-qlat-shuffledfieldswriter)=
#### ShuffledFieldsWriter

- **Constructor:** `ShuffledFieldsWriter(path, new_size_node, is_append=False)` (`__init__` in `qlat/qlat/fields_io.pyx`).
- **Module:** `qlat.fields_io`
- **Inheritance:** none (base is `object`)
- **Purpose:** Writer for a directory of shuffled binary fields (`write`, `flush`, `close`, ...).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `close` | `()` | — |
| `flush` | `()` | — |
| `get_cache_sbs` | `(fsel)` | — |
| `has` | `(fn)` | — |
| `list` | `()` | — |
| `new_size_node` | `()` | — |
| `path` | `()` | — |
| `write` | `(fn, obj)` | — |

| Function | Signature | Module |
|---|---|---|
| `q.check_compressed_eigen_vectors` | `(path)` | `qlat.fields_io` |
| `q.eigen_system_repartition` | `(new_size_node, path, path_new='')` | `qlat.fields_io` |
| `q.fields_build_index` | `(path, new_size_node=None)` | `qlat.fields_io` |
| `qlat.fields_io.fields_has_duplicates` † | `(path, new_size_node=None)` | `qlat.fields_io` |
| `q.list_fields` | `(path, new_size_node=None)` | `qlat.fields_io` |
| `q.properly_truncate_fields` | `(path, is_check_all=False, is_only_check=False, new_size_node=None)` | `qlat.fields_io` |
| `q.show_all_shuffled_fields_writer` | `()` | `qlat.fields_io` |
| `q.truncate_fields` | `(path, fns_keep, new_size_node=None)` | `qlat.fields_io` |
| `q.check_fields` | `(path, is_check_all=True, new_size_node=None)` | `qlat.fields_io_utils` |
| `q.open_fields` | `(path, mode, new_size_node=None)` | `qlat.fields_io_utils` |
| `q.convert_selected_points_dist_type` | `(sp, points_dist_type, *, sp_points_dist_type=None, root=None)` | `qlat.selected_points_io` |
| `q.load_selected_points_list` | `(cls, psel_list, path_list)` | `qlat.selected_points_io` |

(sec-2-6)=
### 2.6 Gauge fields, gauge fixing and topology

Gauge-field and gauge-transform containers, gauge action parameters, gauge fixing, topological/action-density measurements and DWF-QED matrix helpers.

(cls-qlat-gaugefield)=
#### GaugeField

- **Constructor:** `GaugeField(geo=None, multiplicity=4)` (`__init__` in `qlat/qlat/qcd.pyx`).
- **Module:** `qlat.qcd`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** Gauge field (generic `Field` subclass with fixed dtype `ElemTypeColorMatrix` and multiplicity 4) with link traces, plaquettes, unitarization, twist boundary conditions and NERSC-format I/O helpers (`save`, `load`).
- **Methods:** Methods defined on `GaugeField` (including any overrides of `Field`) are listed below; all other public methods of the generic `Field` (47 total) are inherited unchanged (see the class block and `FieldBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `link_trace` | `()` | own (new) |
| `load` | `(path)` | own (new) |
| `plaq` | `()` | own (new) |
| `save` | `(path)` | own (new) |
| `set_rand` | `(rng, sigma=0.5, n_step=1)` | overrides `Field.set_rand` |
| `show_info` | `()` | own (new) |
| `su_projection` | `(tolerance=1e-08)` | own (new) |
| `twist_boundary_at_boundary` | `(lmom=-0.5, mu=3)` | own (new) |
| `unitarize` | `()` | own (new) |

(cls-qlat-gaugetransform)=
#### GaugeTransform

- **Constructor:** `GaugeTransform(geo=None, multiplicity=1)` (`__init__` in `qlat/qlat/qcd.pyx`).
- **Module:** `qlat.qcd`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** Gauge transformation (generic `Field` subclass with fixed dtype `ElemTypeColorMatrix` and multiplicity 1) with inversion, generic Field-format I/O (`save`, `load`) and CPS-format I/O (`save_cps`, `load_cps`).
- **Methods:** Methods defined on `GaugeTransform` (including any overrides of `Field`) are listed below; all other public methods of the generic `Field` (47 total) are inherited unchanged (see the class block and `FieldBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `inv` | `()` | own (new) |
| `load` | `(path)` | own (new) |
| `load_cps` | `(path)` | own (new) |
| `save` | `(path)` | own (new) |
| `save_cps` | `(path)` | own (new) |
| `set_rand` | `(rng, sigma=0.5, n_step=1)` | overrides `Field.set_rand` |
| `unitarize` | `()` | own (new) |

(cls-qlat-gaugeaction)=
#### GaugeAction

- **Constructor:** `GaugeAction(beta, c1=0.0)` (`__init__` in `qlat/qlat/gauge_action.pyx`).
- **Module:** `qlat.gauge_action`
- **Inheritance:** none (base is `object`)
- **Purpose:** Stores the parameters (`beta`, `c1`) of a lattice gauge action (Wilson plaquette with optional rectangle improvement).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `beta` | `()` | — |
| `c1` | `()` | — |

| Function | Signature | Module |
|---|---|---|
| `q.fix_coulomb_gauge` | `(gf, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` | `qlat.gauge_fixing` |
| `q.fix_gauge` | `(gf, dirs, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` | `qlat.gauge_fixing` |
| `q.fix_landau_gauge` | `(gf, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` | `qlat.gauge_fixing` |
| `q.get_gauge_divergence` | `(gf, dirs)` | `qlat.gauge_fixing` |
| `q.get_gauge_functional` | `(gf, dirs)` | `qlat.gauge_fixing` |
| `q.get_unitarity_error` | `(gf)` | `qlat.gauge_fixing` |
| `q.cg_with_m_dwf_qed` | `(f_in5d, gf1, mass, m5, ls, *, t_wick_phase_factor_arr=None, is_dagger=False, stop_rsd=1e-08, max_num_iter=50000)` | `qlat.qcd` |
| `q.gf_avg_link_trace` | `(gf)` | `qlat.qcd` |
| `q.gf_avg_plaq` | `(gf)` | `qlat.qcd` |
| `q.gf_avg_spatial_plaq` | `(gf)` | `qlat.qcd` |
| `q.gf_avg_wilson_loop_normalized_tr` | `(gf, l, t)` | `qlat.qcd` |
| `q.gf_plaq_field` | `(gf)` | `qlat.qcd` |
| `q.gf_reduce_half` | `(gf)` | `qlat.qcd` |
| `q.gf_twist_boundary_at_boundary` | `(gf, lmom=-0.5, mu=3)` | `qlat.qcd` |
| `q.gf_wilson_line_no_comm` | `(wlf, m, gf_ext, path, path_n=None)` | `qlat.qcd` |
| `q.invert_dwf_qed` | `(f_in4d, gf1, mass, m5, ls, *, t_wick_phase_factor_arr=None, is_dagger=False, stop_rsd=1e-08, max_num_iter=50000)` | `qlat.qcd` |
| `qlat.qcd.load_gauge_transform_cps` † | `(gt, path)` | `qlat.qcd` |
| `q.multiply_m_dwf_qed` | `(f_in5d, gf1, mass, m5, ls, *, t_wick_phase_factor_arr=None, is_dagger=False)` | `qlat.qcd` |
| `qlat.qcd.save_gauge_transform_cps` † | `(gt, path)` | `qlat.qcd` |
| `q.set_g_rand_color_matrix_field` | `(fc, rng, sigma, n_steps=1)` | `qlat.qcd` |
| `q.set_tr_less_anti_herm_matrix` | `(fc)` | `qlat.qcd` |
| `q.gf_show_info` | `(gf)` | `qlat.qcd_utils` |
| `q.gf_wilson_lines_no_comm` | `(gf_ext, path_list)` | `qlat.qcd_utils` |
| `q.mk_left_expanded_field` | `(gf)` | `qlat.qcd_utils` |
| `q.gf_plaq_action_density` | `(gf)` | `qlat.topology` |
| `q.gf_plaq_action_density_field` | `(gf)` | `qlat.topology` |
| `q.gf_spatial_plaq_action_density` | `(gf)` | `qlat.topology` |
| `q.gf_spatial_plaq_action_density_field` | `(gf)` | `qlat.topology` |
| `q.gf_topology_field` | `(gf)` | `qlat.topology` |
| `q.gf_topology_field_clf` | `(gf)` | `qlat.topology` |
| `q.gf_topology_terms_field` | `(gf)` | `qlat.topology` |
| `q.gf_topology` | `(gf)` | `qlat.topology_utils` |
| `q.gf_topology_clf` | `(gf)` | `qlat.topology_utils` |
| `q.gf_topology_terms` | `(gf)` | `qlat.topology_utils` |

(sec-2-7)=
### 2.7 Smearing and Wilson flow

Gauge-field smearing (APE, HYP, stout), Wilson-flow evolution, tree gauge fixing, propagator/fermion spatial smearing and flow-scale observables.

| Function | Signature | Module |
|---|---|---|
| `q.get_plaq_factor_for_gf_scale_flow` | `(total_site, is_spatial, t_dir)` | `qlat.flow_scale` |
| `q.gf_energy_density_dir_tslice` | `(gf, *, t_dir=None)` | `qlat.flow_scale` |
| `q.gf_flow_record` | `(gf, step_size, num_step, *, flow_time=None, is_spatial=None, t_dir=None, integrator_type=None)` | `qlat.flow_scale` |
| `q.gf_flow_scale` | `(gf, step_size, *, is_spatial=None, t_dir=None, integrator_type=None)` | `qlat.flow_scale` |
| `q.gf_plaq_tslice` | `(gf, *, t_dir=None)` | `qlat.flow_scale` |
| `q.run_flow_scale` | `(fn_out, *, get_gf=None, fn_gf=None, params=None)` | `qlat.flow_scale` |
| `q.gf_ape_smear` | `(gf, alpha, num_step=1)` | `qlat.smear` |
| `q.gf_ape_smear_no_proj` | `(gf, alpha, num_step=1, accumulated_alpha=0.5)` | `qlat.smear` |
| `q.gf_ape_smear_no_proj_rescaling` | `(gf, alpha, num_step=1)` | `qlat.smear` |
| `q.gf_ape_smear_spatial` | `(gf, alpha, num_step=1)` | `qlat.smear` |
| `q.gf_hyp_smear` | `(gf, alpha1, alpha2, alpha3, num_step=1)` | `qlat.smear` |
| `q.gf_su_projection` | `(gf, tolerance=1e-08)` | `qlat.smear` |
| `q.prop_smear` | `(prop, gf, coef, num_step=1, mom=None, smear_in_time_dir=False, mode='qlat')` | `qlat.smear` |
| `q.prop_spatial_smear_no_comm` | `(ff_list, gf, coef, step, mom=None)` | `qlat.smear` |
| `qlat.smear_prop.get_prop_spatial_smear_chunk_plan` † | `(gf, num_field)` | `qlat.smear_prop` |
| `q.prop_spatial_smear` | `(ff_list, gf, coef, num_step=1, mom=None, *, chunk_size=None)` | `qlat.smear_prop` |
| `qlat.smear_prop.prop_spatial_smear_chunk` † | `(ff_list, plan, coef, num_step, mom)` | `qlat.smear_prop` |
| `qlat.smear_prop.prop_spatial_smear_chunk_planner` † | `(gf, num_field)` | `qlat.smear_prop` |
| `q.gf_energy_density` | `(gf)` | `qlat.wilson_flow` |
| `q.gf_energy_density_dir_field` | `(gf)` | `qlat.wilson_flow` |
| `q.gf_energy_density_field` | `(gf)` | `qlat.wilson_flow` |
| `q.gf_energy_derivative_density_field` | `(gf, *, epsilon=0.0125, c1=0.0, wilson_flow_integrator_type=None)` | `qlat.wilson_flow` |
| `qlat.wilson_flow.gf_local_avg_plaq` † | `(gf, block_site)` | `qlat.wilson_flow` |
| `q.gf_plaq_flow_force` | `(gf, plaq_factor)` | `qlat.wilson_flow` |
| `q.gf_stout_smear` | `(gf, step_size, num_step=1)` | `qlat.wilson_flow` |
| `q.gf_stout_smear_block` | `(gf, block_site, step_size, num_step=1)` | `qlat.wilson_flow` |
| `q.gf_stout_smear_local` | `(gf, block_site, step_size, num_step=1)` | `qlat.wilson_flow` |
| `q.gf_wilson_flow_force` | `(gf, c1=0.0)` | `qlat.wilson_flow` |
| `q.gf_wilson_flow_step` | `(gf, epsilon, *, c1=0.0, wilson_flow_integrator_type=None)` | `qlat.wilson_flow` |
| `q.gt_block_tree_gauge` | `(gf, *, block_site=None, new_size_node=None, is_uniform=True, stout_smear_step_size=0.125, num_smear_step=4, f_dir_list=None, rs_f_dir=None)` | `qlat.wilson_flow` |
| `q.gt_local_tree_gauge` | `(gf, f_dir, num_step)` | `qlat.wilson_flow` |
| `q.mk_local_tree_gauge_f_dir` | `(geo, block_site, is_uniform, rs)` | `qlat.wilson_flow` |
| `q.gf_wilson_flow` | `(gf, flow_time, steps, *, c1=0.0, existing_flow_time=0.0, wilson_flow_integrator_type=None)` | `qlat.wilson_flow_utils` |

(sec-2-8)=
### 2.8 Fermion, QM and scalar actions; FTHMC

Parameter classes and force/evolution helpers for fermion, scalar and QM actions, plus flowed-HMC (ftHMC) utilities.

(cls-qlat-fermionaction)=
#### FermionAction

- **Constructor:** `FermionAction(*, mass, ls, m5, mobius_scale=1.0, omega=None)` (`__init__` in `qlat/qlat/fermion_action.pyx`).
- **Module:** `qlat.fermion_action`
- **Inheritance:** none (base is `object`)
- **Purpose:** Fermion action parameterisation for Mobius and ZMobius domain-wall fermions (module docstring); exposes `mass`, `ls`, `m5`, `mobius_scale` and `omega`.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `ls` | `()` | — |
| `m5` | `()` | — |
| `mass` | `()` | — |
| `mobius_scale` | `()` | — |
| `omega` | `()` | — |

(cls-qlat-scalaraction)=
#### ScalarAction

- **Constructor:** `ScalarAction(m_sq, lmbd, alpha)` (`__init__` in `qlat/qlat/scalar_action.pyx`).
- **Module:** `qlat.scalar_action`
- **Inheritance:** none (base is `object`)
- **Purpose:** Scalar-field action for HMC providing force evaluation, field evolution and Hamiltonian routines.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `action_node` | `(sf)` | — |
| `alpha` | `()` | — |
| `axial_current_node` | `(axial_current, sf)` | — |
| `get_polar_field` | `(polar_field, field)` | — |
| `hmc_estimate_mass` | `(masses, field_ft, force_ft, phi0)` | — |
| `hmc_field_evolve` | `(sf_ft, sm_ft, masses, step_size)` | — |
| `hmc_m_hamilton_node` | `(sf, masses)` | — |
| `hmc_predict_field` | `(field_ft, momentum_ft, masses, vev_sigma)` | — |
| `hmc_set_force` | `(sm_force, sf)` | — |
| `hmc_set_rand_momentum` | `(sm_complex, masses, rs)` | — |
| `lmbd` | `()` | — |
| `m_sq` | `()` | — |
| `set_complex_from_double` | `(cf, sf)` | — |
| `set_double_from_complex` | `(sf, cf)` | — |
| `sum_sq` | `(sf)` | — |
| `to_mass_factor` | `(sin_domega)` | — |

(cls-qlat-qmaction)=
#### QMAction

- **Constructor:** `QMAction(alpha, beta, V_FV_min, FV_offset, TV_offset, barrier_strength, L, M, epsilon, t_FV_out, t_FV_mid, dt, measure_offset_L, measure_offset_M)` (`__init__` in `qlat/qlat/qm_action.pyx`).
- **Module:** `qlat.qm_action`
- **Inheritance:** none (base is `object`)
- **Purpose:** Quantum-mechanical action for HMC with configurable confining barrier strength and finite-volume parameters.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `L` | `()` | — |
| `M` | `()` | — |
| `V` | `(x, t)` | — |
| `action_node` | `(f)` | — |
| `alpha` | `()` | — |
| `barrier_strength` | `()` | — |
| `beta` | `()` | — |
| `dV` | `(x, t)` | — |
| `dt` | `()` | — |
| `hmc_field_evolve` | `(f, m, step_size)` | — |
| `hmc_m_hamilton_node` | `(m)` | — |
| `hmc_set_force` | `(force, f)` | — |
| `hmc_set_rand_momentum` | `(m, rs)` | — |
| `sum_sq` | `(f)` | — |
| `t_FV` | `()` | — |
| `t_FV_mid` | `()` | — |
| `t_FV_out` | `()` | — |

(cls-qlat-flowinfo)=
#### FlowInfo

- **Constructor:** `FlowInfo()` (`__cinit__` in `qlat/qlat/fthmc.pyx`).
- **Module:** `qlat.fthmc`
- **Inheritance:** none (base is `object`)
- **Purpose:** Records the sequence of flow steps used by ftHMC (`add_flow`, `add_rand_order_flow`, ...).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `add_flow` | `(eo, mu, epsilon, flow_size=1)` | — |
| `add_rand_order_flow` | `(rng, epsilon, *args)` | — |
| `show` | `()` | — |

| Function | Signature | Module |
|---|---|---|
| `q.get_ls_fermion_action` | `(fa)` | `qlat.fermion_action` |
| `q.get_m5_fermion_action` | `(fa)` | `qlat.fermion_action` |
| `q.get_mass_fermion_action` | `(fa)` | `qlat.fermion_action` |
| `q.get_mobius_scale_fermion_action` | `(fa)` | `qlat.fermion_action` |
| `q.get_omega_fermion_action` | `(fa)` | `qlat.fermion_action` |
| `q.set_fermion_action` | `(fa_new, fa)` | `qlat.fermion_action` |
| `q.add_flow_flow_info` | `(fi, eo, mu, epsilon, flow_size=1)` | `qlat.fthmc` |
| `q.add_rand_order_flow2_flow_info` | `(fi, rs, epsilon, epsilon2)` | `qlat.fthmc` |
| `q.add_rand_order_flow_flow_info` | `(fi, rs, epsilon)` | `qlat.fthmc` |
| `q.gf_flow` | `(gf, gf0, fi)` | `qlat.fthmc` |
| `q.gf_flow_inv` | `(gf, gf1, fi)` | `qlat.fthmc` |
| `q.gf_hamilton_flowed_node` | `(gf0, ga, fi)` | `qlat.fthmc` |
| `q.set_gm_force_flowed` | `(gm_force, gf0, ga, fi)` | `qlat.fthmc` |
| `q.set_gm_force_flowed_no_det` | `(gm_force, gm_force_pre, gf0, fi)` | `qlat.fthmc` |
| `q.show_flow_info` | `(fi)` | `qlat.fthmc` |
| `q.V_qm_action` | `(qma, x0=0.0, x1=0.0, t=0)` | `qlat.qm_action` |
| `q.action_node_qm_action` | `(qma, f)` | `qlat.qm_action` |
| `q.dV_qm_action` | `(qma, x0=0.0, x1=0.0, t=0, idx=0)` | `qlat.qm_action` |
| `q.get_L_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_M_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_alpha_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_barrier_strength_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_beta_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_dt_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_t_FV_mid_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.get_t_FV_out_qm_action` | `(qma)` | `qlat.qm_action` |
| `q.hmc_field_evolve_qm_action` | `(qma, f, m, step_size)` | `qlat.qm_action` |
| `q.hmc_m_hamilton_node_qm_action` | `(qma, m)` | `qlat.qm_action` |
| `q.hmc_set_force_qm_action` | `(qma, force, f)` | `qlat.qm_action` |
| `q.hmc_set_rand_momentum_qm_action` | `(qma, m, rs)` | `qlat.qm_action` |
| `q.set_qm_action` | `(qma_new, qma)` | `qlat.qm_action` |
| `q.sum_sq_qm_action` | `(qma, f)` | `qlat.qm_action` |
| `q.get_alpha_scalar_action` | `(sa)` | `qlat.scalar_action` |
| `q.get_lmbd_scalar_action` | `(sa)` | `qlat.scalar_action` |
| `q.get_m_sq_scalar_action` | `(sa)` | `qlat.scalar_action` |
| `q.set_scalar_action` | `(sa_new, sa)` | `qlat.scalar_action` |
| `q.hmc_estimate_mass_scalar_action` | `(sa, masses, field_ft, force_ft, phi0)` | `qlat.scalar_action_utils` |
| `q.to_mass_factor_scalar_action` | `(sa, sin_domega)` | `qlat.scalar_action_utils` |

`hmc_estimate_mass_scalar_action` and `to_mass_factor_scalar_action` are cqlat-compatible entry points for the corresponding `ScalarAction` methods (docstrings).

(sec-2-9)=
### 2.9 Pure-gauge HMC

Gauge momentum, Hamiltonians, forces, the force-gradient integrator, Metropolis acceptance and HMC diagnostics.

(cls-qlat-gaugemomentum)=
#### GaugeMomentum

- **Constructor:** `GaugeMomentum(geo=None)` (`__init__` in `qlat/qlat/hmc.pyx`).
- **Module:** `qlat.hmc`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** Conjugate momentum field (generic `Field` subclass with fixed dtype `ElemTypeColorMatrix` and multiplicity 4, one anti-Hermitian matrix per lattice direction).
- **Methods:** Methods defined on `GaugeMomentum` (including any overrides of `Field`) are listed below; all other public methods of the generic `Field` (47 total) are inherited unchanged (see the class block and `FieldBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `set_rand` | `(rng, sigma=1.0)` | overrides `Field.set_rand` |
| `set_rand_fa` | `(mf, rng)` | own (new) |

| Function | Signature | Module |
|---|---|---|
| `q.dot_gauge_momentum` | `(gm1, gm2)` | `qlat.hmc` |
| `q.field_color_matrix_exp` | `(fc1, coef)` | `qlat.hmc` |
| `q.field_color_matrix_mul` | `(fc1, fc2)` | `qlat.hmc` |
| `q.gf_evolve` | `(gf, gm, step_size)` | `qlat.hmc` |
| `q.gf_evolve_dual` | `(gf, gm_dual, step_size)` | `qlat.hmc` |
| `q.gf_evolve_fa` | `(gf, gm, mf, step_size)` | `qlat.hmc` |
| `q.gf_evolve_fa_dual` | `(gf, gm_dual, mf_dual, step_size)` | `qlat.hmc` |
| `q.gf_hamilton_node` | `(gf, ga)` | `qlat.hmc` |
| `q.gm_apply_gauge_transformation` | `(gm, gt, is_dagger=False)` | `qlat.hmc` |
| `q.gm_hamilton_node` | `(gm)` | `qlat.hmc` |
| `q.gm_hamilton_node_fa` | `(gm, mf)` | `qlat.hmc` |
| `q.project_gauge_transform` | `(gm, gm_dual, mf, mf_dual)` | `qlat.hmc` |
| `q.set_anti_hermitian_matrix_from_basis` | `(fc, basis)` | `qlat.hmc` |
| `q.set_basis_from_anti_hermitian_matrix` | `(basis, fc)` | `qlat.hmc` |
| `q.set_gauge_transform_momentum` | `(gm, gm_dual, gtm)` | `qlat.hmc` |
| `q.set_gm_force` | `(gm_force, gf, ga)` | `qlat.hmc` |
| `q.set_gm_force_dual` | `(gm_force_dual, gf, gm_force)` | `qlat.hmc` |
| `q.set_rand_gauge_momentum` | `(gm, sigma, rng)` | `qlat.hmc` |
| `q.set_rand_gauge_momentum_fa` | `(gm, mf, rng)` | `qlat.hmc` |
| `q.display_gauge_field_info_table_with_wilson_flow` | `(fn_gf_info, fn_wilson_flow_energy, gf, flow_time, flow_steps, steps, c1=0.0)` | `qlat.hmc_stats` |
| `q.display_gm_force_magnitudes` | `(gm_force, n_elems)` | `qlat.hmc_stats` |
| `q.get_gm_force_magnitudes` | `(gm_force, n_elems)` | `qlat.hmc_stats` |
| `q.save_gm_force_magnitudes_list` | `(fn)` | `qlat.hmc_stats` |
| `q.gm_evolve_fg_pure_gauge` | `(gm, gf_init, ga, fg_dt, dt)` | `qlat.hmc_utils` |
| `q.metropolis_accept` | `(delta_h, traj, rs)` | `qlat.hmc_utils` |
| `q.run_hmc_evolve_pure_gauge` | `(gm, gf, ga, n_step, md_time=1.0)` | `qlat.hmc_utils` |
| `q.run_hmc_pure_gauge` | `(gf, ga, traj, rs, *, is_reverse_test=False, n_step=6, md_time=1.0, is_always_accept=False)` | `qlat.hmc_utils` |

(sec-2-10)=
### 2.10 CGFHMC schedules and momentum refresh

Canonical gauge-fixed HMC (CGFHMC) helpers: Fourier shell masks, compact refresh schedules, mode-dependent momentum refresh and trajectory drivers.

| Function | Signature | Module |
|---|---|---|
| `q.c_field_from_file` | `(path)` | `qlat.cgfhmc` |
| `q.c_field_from_schedule` | `(schedule, geo, step, n_shells=None)` | `qlat.cgfhmc` |
| `q.generate_c_field` | `(geo, func)` | `qlat.cgfhmc` |
| `q.get_schedule_summary` | `(schedule, geo=None, *, n_step=None, tk_source=None)` | `qlat.cgfhmc` |
| `q.get_shell_mask` | `(geo, n_shells=14, d_shell=None)` | `qlat.cgfhmc` |
| `q.k_squared` | `(geo)` | `qlat.cgfhmc` |
| `q.k_vectors` | `(geo)` | `qlat.cgfhmc` |
| `q.partial_refresh_momentum_mode` | `(gm, rng, c_field)` | `qlat.cgfhmc` |
| `q.regularize_c_field` | `(c, *, in_place=False, allow_nan='raise')` | `qlat.cgfhmc` |
| `q.resolve_k_cut` | `(geo, units)` | `qlat.cgfhmc` |
| `q.run_hmc_cgfhmc_pure_gauge` | `(gf, ga, traj, rs, *, c_field=None, c_schedule=None, is_reverse_test=False, n_step=6, md_time=1.0, is_always_accept=False, gauge_fix_max_iter=25, gauge_fix_eps=1e-10, gauge_fix_alpha=0.1, gauge_fix_check_every=25, info_out=None)` | `qlat.cgfhmc` |
| `q.schedule_fire_steps` | `(schedule, n_step)` | `qlat.cgfhmc` |
| `q.schedule_from_periods` | `(periods, n_shells=None)` | `qlat.cgfhmc` |
| `q.schedule_from_steps` | `(steps, n_shells=None)` | `qlat.cgfhmc` |
| `q.schedule_from_tk` | `(*, n_shells=None, rounding='nearest', n_step=None)` | `qlat.cgfhmc` |
| `q.schedule_n_step_hint` | `(schedule)` | `qlat.cgfhmc` |
| `q.schedule_sha256` | `(schedule)` | `qlat.cgfhmc` |
| `q.schedule_step_weights` | `(schedule, step, n_shells=None)` | `qlat.cgfhmc` |
| `q.validate_schedule` | `(schedule, n_shells=None)` | `qlat.cgfhmc` |

(sec-2-11)=
### 2.11 Propagators, sources and contractions

Propagator containers, source and free-field helpers, and conserved-point/HVP/pion/HLbL contraction routines.

(cls-qlat-fermionfield4d)=
#### FermionField4d

- **Constructor:** `FermionField4d(geo=None, multiplicity=1)` (`__init__` in `qlat/qlat/propagator.pyx`).
- **Module:** `qlat.propagator`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** Fermion-field container: generic `Field` subclass with fixed dtype `ElemTypeWilsonVector` and multiplicity 1.
- **Methods:** No public methods are defined on `FermionField4d`; all 47 public methods are inherited unchanged from the generic `Field`/`FieldBase` (see the class block and `FieldBase` table).

(cls-qlat-prop)=
#### Prop

- **Constructor:** `Prop(geo=None, multiplicity=1)` (`__init__` in `qlat/qlat/propagator.pyx`).
- **Module:** `qlat.propagator`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** Propagator container: generic `Field` subclass with fixed dtype `ElemTypeWilsonMatrix` and multiplicity 1; adds `get_elem_wm` and a time-slice sum that returns a `PselProp`.
- **Methods:** Methods defined on `Prop` (including any overrides of `Field`) are listed below; all other public methods of the generic `Field` (47 total) are inherited unchanged (see the class block and `FieldBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `get_elem_wm` | `(index, m=0)` | own (new) |
| `glb_sum_tslice` | `(*, t_dir=3)` | overrides `Field.glb_sum_tslice` |

(cls-qlat-selprop)=
#### SelProp

- **Constructor:** `SelProp(fsel=None, multiplicity=1)` (`__init__` in `qlat/qlat/propagator.pyx`).
- **Module:** `qlat.propagator`
- **Inheritance:** `SelectedField` → `SelectedFieldBase`
- **Purpose:** Selected propagator: generic `SelectedField` subclass with fixed dtype `ElemTypeWilsonMatrix` and multiplicity 1; adds `get_elem_wm`.
- **Methods:** Methods defined on `SelProp` (including any overrides of `SelectedField`) are listed below; all other public methods of the generic `SelectedField` (36 total) are inherited unchanged (see the class block and `SelectedFieldBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `get_elem_wm` | `(idx, m=0)` | own (new) |

(cls-qlat-pselprop)=
#### PselProp

- **Constructor:** `PselProp(*args)` (`__init__` in `qlat/qlat/propagator.pyx`). Accepted forms: `PselProp()`; `PselProp(psel)`; `PselProp(psel, 1)` (multiplicity must be 1); `SelProp`-based forms forwarded to `SelectedPoints.__init__` (source checks `isinstance(args[0], SelProp)`).
- **Module:** `qlat.propagator`
- **Inheritance:** `SelectedPoints` → `SelectedPointsBase`
- **Purpose:** Propagator stored at selected points: generic `SelectedPoints` subclass with fixed dtype `ElemTypeWilsonMatrix` and multiplicity 1; adds `get_elem_wm` and `SelProp` constructor forms.
- **Methods:** Methods defined on `PselProp` (including any overrides of `SelectedPoints`) are listed below; all other public methods of the generic `SelectedPoints` (28 total) are inherited unchanged (see the class block and `SelectedPointsBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `get_elem_wm` | `(idx, m=0)` | own (new) |

(cls-qlat-spinprop)=
#### SpinProp

- **Constructor:** `SpinProp(geo=None, multiplicity=1)` (`__init__` in `qlat/qlat/propagator.pyx`).
- **Module:** `qlat.propagator`
- **Inheritance:** `Field` → `FieldBase`
- **Purpose:** Spin-matrix propagator: generic `Field` subclass with fixed dtype `ElemTypeSpinMatrix` and multiplicity 1; adds `get_elem_sm` and a time-slice sum override.
- **Methods:** Methods defined on `SpinProp` (including any overrides of `Field`) are listed below; all other public methods of the generic `Field` (47 total) are inherited unchanged (see the class block and `FieldBase` table).

| Method | Signature | Origin/Notes |
|---|---|---|
| `get_elem_sm` | `(index, m=0)` | own (new) |
| `glb_sum_tslice` | `(*, t_dir=3)` | overrides `Field.glb_sum_tslice` |

(cls-qlat-currentmoments)=
#### CurrentMoments

- **Constructor:** `CurrentMoments(*args)` (`__init__` in `qlat/qlat/hlbl_contract.pyx`). Accepted forms: `CurrentMoments()`; `CurrentMoments(current, psel_d_prob_xy)` (`current` is a `SelectedPoints`; `psel_d_prob_xy` is a `SelectedPoints`).
- **Module:** `qlat.hlbl_contract`
- **Inheritance:** none (base is `object`)
- **Purpose:** Stores HLbL current moments; `set_from_current` builds it from a local current and a point-probability field.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(is_copying_data=True)` | — |
| `glb_sum` | `()` | — |
| `set_from_current` | `(current, psel_d_prob_xy)` | — |

| Function | Signature | Module |
|---|---|---|
| `q.contract_chvp_16` | `(prop1, prop2)` | `qlat.contract_field` |
| `q.contract_chvp3_field` | `(prop1, prop2, tslice)` | `qlat.contract_hvp` |
| `q.contract_pion_field` | `(prop, tslice)` | `qlat.contract_pion` |
| `q.contract_four_pair_labels` | `(tags)` | `qlat.hlbl_contract` |
| `q.contract_four_pair_no_glb_sum` | `(coef, psel_prob, psel_d_prob, idx_xg_x, idx_xg_y, smf_d, sc_xy, sc_yx, cm_xy, cm_yx, inv_type, tags, r_sq_limit, muon_mass, z_v)` | `qlat.hlbl_contract` |
| `q.contract_two_plus_two_pair_labels` | `()` | `qlat.hlbl_contract` |
| `q.contract_two_plus_two_pair_no_glb_sum` | `(coef, psel_prob, psel_lps_prob, idx_xg_x, lps_hvp_x, edl_list_c, r_sq_limit, muon_mass, z_v)` | `qlat.hlbl_contract` |
| `q.mk_local_current_from_props` | `(sprop1, sprop2)` | `qlat.hlbl_contract` |
| `q.mk_m_z_field_tag` | `(psel_d, xg_x, xg_y, a, tag)` | `qlat.hlbl_contract` |
| `q.mk_psel_d_prob_xy` | `(psel_prob, psel_d_prob, idx_xg_x, idx_xg_y)` | `qlat.hlbl_contract` |
| `q.convert_mspincolor_from_wm` | `(prop_wm)` | `qlat.propagator` |
| `q.convert_wm_from_mspincolor` | `(prop_msc)` | `qlat.propagator` |
| `q.flip_tpbc_with_tslice` | `(prop, tslice_flip_tpbc)` | `qlat.propagator` |
| `qlat.propagator.flip_tpbc_with_tslice_s_prop` † | `(s_prop, tslice_flip_tpbc)` | `qlat.propagator` |
| `qlat.propagator.flip_tpbc_with_tslice_sp_prop` † | `(sp_prop, tslice_flip_tpbc)` | `qlat.propagator` |
| `q.free_invert` | `(prop_src, mass, m5=1.0, momtwist=None)` | `qlat.propagator` |
| `q.free_mom_invert` | `(prop_src, mass, m5=1.0, momtwist=None)` | `qlat.propagator` |
| `q.free_scalar_deriv_mom` | `(f, deriv, momtwist=None, *, even_deriv_kernel=None)` | `qlat.propagator` |
| `q.free_scalar_mom_invert` | `(f, mass, momtwist=None)` | `qlat.propagator` |
| `q.get_rand_u1_sol` | `(prop_sol, fu1, sel)` | `qlat.propagator` |
| `q.invert_qed` | `(sp_src, gf1, mass, m5, ls, *, t_wick_phase_factor_arr=None, is_dagger=False, stop_rsd=1e-08, max_num_iter=50000)` | `qlat.propagator` |
| `q.mk_ff_list_from_prop` | `(prop)` | `qlat.propagator` |
| `q.mk_point_src` | `(geo, xg, value=(1+0j))` | `qlat.propagator` |
| `q.mk_prop_from_ff_list` | `(ff_list)` | `qlat.propagator` |
| `q.mk_rand_u1_src` | `(sel, rs)` | `qlat.propagator` |
| `q.mk_rand_vol_u1` | `(geo, multiplicity, rs)` | `qlat.propagator` |
| `q.mk_rand_vol_u1_src` | `(fu1)` | `qlat.propagator` |
| `q.mk_wall_src` | `(geo, tslice, lmom=None)` | `qlat.propagator` |
| `q.set_point_src` | `(prop_src, geo, xg, value=(1+0j))` | `qlat.propagator` |
| `qlat.propagator.set_rand_u1_sol_fsel` † | `(sf_prop, prop, fu1, fsel)` | `qlat.propagator` |
| `qlat.propagator.set_rand_u1_sol_psel` † | `(sp_prop, prop, fu1, psel)` | `qlat.propagator` |
| `qlat.propagator.set_rand_u1_src_fsel` † | `(prop, fu1, fsel, rs)` | `qlat.propagator` |
| `qlat.propagator.set_rand_u1_src_psel` † | `(prop, fu1, psel, geo, rs)` | `qlat.propagator` |
| `qlat.propagator.set_rand_vol_u1` † | `(fu1, geo, multiplicity, rs)` | `qlat.propagator` |
| `qlat.propagator.set_rand_vol_u1_src` † | `(prop_src, fu1)` | `qlat.propagator` |
| `q.set_wall_src` | `(prop_src, geo, tslice, lmom=None)` | `qlat.propagator` |
| `q.free_scalar_invert` | `(src, mass, *, momtwist=None, mode_fft=1)` | `qlat.propagator_utils` |
| `q.free_scalar_invert_deriv` | `(src, mass, *, momtwist=None, mode_fft=1, deriv=None, even_deriv_kernel=None)` | `qlat.propagator_utils` |
| `q.mk_rand_u1_prop` | `(inv, sel, rs)` | `qlat.propagator_utils` |

(sec-2-12)=
### 2.12 Muon-line integrals

Computing, saving/loading and querying the HLbL muon-line tensor integrals.

| Function | Signature | Module |
|---|---|---|
| `q.calc_muon_line_m` | `(x, y, eps)` | `qlat.muon_line` |
| `q.clear_muon_line_interpolations` | `()` | `qlat.muon_line` |
| `q.compute_save_muonline_interpolation` | `(path, dims, eps)` | `qlat.muon_line` |
| `q.get_muon_line_m` | `(x, y, z, idx, eps)` | `qlat.muon_line` |
| `q.get_muon_line_m_extra` | `(x, y, z, tag)` | `qlat.muon_line` |
| `q.get_muon_line_m_extra_lat` | `(x, y, z, total_site, a, tag)` | `qlat.muon_line` |
| `q.get_muon_line_m_extra_weights` | `()` | `qlat.muon_line` |
| `q.get_number_of_muon_line_interpolations` | `()` | `qlat.muon_line` |
| `q.has_cuba` | `()` | `qlat.muon_line` |
| `q.load_multiple_muonline_interpolations` | `(path, idx_list)` | `qlat.muon_line` |
| `q.set_muon_line_m_extra_weights` | `(weights=None)` | `qlat.muon_line` |
| `q.test_integration_multi_dimensional` | `()` | `qlat.muon_line` |

(sec-2-13)=
### 2.13 Inverters

Inverter base/domain-wall classes and stopping/iteration settings, plus free-field and gauge-transform inverter wrappers.

(cls-qlat-inverter)=
#### Inverter

- **Constructor:** `Inverter()` (implicit no-argument constructor; `qlat/qlat/inverter.pyx` has no explicit `__init__`).
- **Module:** `qlat.inverter`
- **Inheritance:** none (base is `object`)
- **Purpose:** Base class for fermion-matrix inverters; `InverterDomainWall`, `InverterDwfFreeField` and `InverterGaugeTransform` derive from it.
- **Methods:** No public methods.

(cls-qlat-inverterdomainwall)=
#### InverterDomainWall

- **Constructor:** `InverterDomainWall(*, gf, fa, qtimer=TimerNone())` (`__init__` in `qlat/qlat/inverter.pyx`).
- **Module:** `qlat.inverter`
- **Inheritance:** `Inverter`
- **Purpose:** Domain-wall fermion inverter built from a `GaugeField` and a `FermionAction`; exposes stopping-residual, iteration and mixed-precision settings. (Inversion is invoked with `inverter * prop_src`; `__mul__` is an operator dunder and not listed in the method table.)
- **Methods:** Methods defined on `InverterDomainWall` are listed below; base `Inverter` exposes no public methods.

| Method | Signature | Origin/Notes |
|---|---|---|
| `max_mixed_precision_cycle` | `()` | own (new) |
| `max_num_iter` | `()` | own (new) |
| `set_max_mixed_precision_cycle` | `(max_mixed_precision_cycle)` | own (new) |
| `set_max_num_iter` | `(max_num_iter)` | own (new) |
| `set_stop_rsd` | `(stop_rsd)` | own (new) |
| `stop_rsd` | `()` | own (new) |

(cls-qlat-inverterdwffreefield)=
#### InverterDwfFreeField

- **Constructor:** `InverterDwfFreeField(*, mass, m5=1.0, momtwist=None, qtimer=TimerNone())` (`inspect.signature`).
- **Module:** `qlat.inverter_utils`
- **Inheritance:** `Inverter`
- **Purpose:** Free-field domain-wall inverter (`mass`, `m5`, `momtwist`, `timer`); inversion is invoked with `inverter * prop_src` (`__mul__`, not listed).
- **Methods:** No public methods (own or inherited); base `Inverter` exposes no public methods.

(cls-qlat-invertergaugetransform)=
#### InverterGaugeTransform

- **Constructor:** `InverterGaugeTransform(*, inverter, gt, qtimer=TimerNone())` (`inspect.signature`).
- **Module:** `qlat.inverter_utils`
- **Inheritance:** `Inverter`
- **Purpose:** Inverter wrapper applying gauge transformations (`gt`, `gt_inv`) around a wrapped inverter; inversion is invoked with `inverter * prop_src` (`__mul__`, not listed).
- **Methods:** No public methods (own or inherited); base `Inverter` exposes no public methods.

(cls-qlat-eigsystem)=
#### EigSystem

- **Constructor:** `EigSystem()` (`inspect.signature`).
- **Module:** `qlat.inverter_utils`
- **Inheritance:** none (base is `object`)
- **Purpose:** Empty placeholder class (`class EigSystem: pass`) in `qlat.inverter_utils`.
- **Methods:** No public methods.

| Function | Signature | Module |
|---|---|---|
| `q.get_max_mixed_precision_cycle_inverter_domain_wall` | `(inv)` | `qlat.inverter` |
| `q.get_max_num_iter_inverter_domain_wall` | `(inv)` | `qlat.inverter` |
| `q.get_stop_rsd_inverter_domain_wall` | `(inv)` | `qlat.inverter` |
| `q.invert_inverter_domain_wall` | `(prop_sol, prop_src, inv)` | `qlat.inverter` |
| `q.set_max_mixed_precision_cycle_inverter_domain_wall` | `(inv, max_mixed_precision_cycle)` | `qlat.inverter` |
| `q.set_max_num_iter_inverter_domain_wall` | `(inv, max_num_iter)` | `qlat.inverter` |
| `q.set_stop_rsd_inverter_domain_wall` | `(inv, stop_rsd)` | `qlat.inverter` |

(sec-2-14)=
### 2.14 Instanton-map analysis

Instanton detection from plaquette-dependent Wilson flow, topological counting and density observables.

(cls-qlat-instantonmap)=
#### InstantonMap

- **Constructor:** `InstantonMap(*, total_site=None, topo_sphere_sum_radius_list=None, dis_sqr_limit=None, threshold=None)` (`inspect.signature`).
- **Module:** `qlat.instanton_map`
- **Inheritance:** none (base is `object`)
- **Purpose:** Instanton-detection container produced by `compute_inst_map`; holds `inst_list`/`active_inst_list` with per-instanton dict entries documented in the class docstring.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `acc_time` | `(step_size)` | — |
| `acc_topo_info` | `(f_plaq, f_topo=None)` | — |
| `convert_xg` | `(xg)` | — |
| `half_lattice` | `()` | — |
| `shift` | `(shift)` | — |

| Function | Signature | Module |
|---|---|---|
| `q.compute_inst_map` | `(gf, *, dis_sqr_limit=None, threshold=None, topo_sphere_sum_radius_list=None, plaq_min_threshold=None, max_spacing=None, flow_step_size_list=None, flow_num_step_list=None)` | `qlat.instanton_map` |
| `q.displayln_info_inst_map_obj` | `(inst_map_obj)` | `qlat.instanton_map` |
| `q.displayln_info_p_inst` | `(p_inst)` | `qlat.instanton_map` |
| `q.displayln_info_p_inst_list` | `(p_inst_list)` | `qlat.instanton_map` |
| `q.displayln_info_topo_info` | `(topo_info)` | `qlat.instanton_map` |
| `q.get_extreme_plaq_xg_list` | `(plaq_xg_arr, f_plaq, threshold)` | `qlat.instanton_map` |
| `q.get_group_extreme_plaq_xg_list` | `(extreme_plaq_xg_list, total_site, dis_sqr_limit)` | `qlat.instanton_map` |
| `q.get_tot_inst_count` | `(p_inst_list, flow_time)` | `qlat.instanton_map` |
| `q.get_tot_topo_count` | `(p_inst_list, flow_time)` | `qlat.instanton_map` |
| `q.gf_energy_derivative_density_field_topo` | `(gf, *, epsilon=0.0125, flow_typw=None, wilson_flow_integrator_type=None)` | `qlat.instanton_map` |
| `q.gf_flow_topo` | `(gf, step_size, flow_type=None, wilson_flow_integrator_type=None)` | `qlat.instanton_map` |
| `q.mk_plaq_xg_arr` | `(geo)` | `qlat.instanton_map` |
| `q.point_d_dis_sqr` | `(x, y, total_site)` | `qlat.instanton_map` |
| `q.process_inst_list` | `(inst_list)` | `qlat.instanton_map` |
| `q.smear_measure_topo` | `(gf, smear_info_list=None, *, energy_derivative_info=None, info_path=None, density_field_path=None, is_show_topo_terms=False)` | `qlat.instanton_map` |

(sec-2-15)=
### 2.15 Point-set splitting and distance trees

Splitting `PointsSelection`s to increase pairwise separation, backed by point-distance sets and trees.

(cls-qlat-pointsdistanceset)=
#### PointsDistanceSet

- **Constructor:** `PointsDistanceSet(psel=None)` (`inspect.signature`).
- **Module:** `qlat.psel_split`
- **Inheritance:** none (base is `object`)
- **Purpose:** Set of selected points with nearest-neighbour queries, backed by a `PointsDistanceTree` (attributes `total_site`, `tree`).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `add` | `(xg)` | — |
| `check` | `()` | — |
| `count` | `()` | — |
| `find_closest_n_point_list` | `(xg, n)` | — |
| `find_closest_point_list` | `(xg)` | — |
| `list` | `()` | — |
| `set_psel` | `(psel)` | — |

(cls-qlat-pointsdistancetree)=
#### PointsDistanceTree

- **Constructor:** `PointsDistanceTree()` (`inspect.signature`).
- **Module:** `qlat.psel_split`
- **Inheritance:** none (base is `object`)
- **Purpose:** Spatial tree of lattice points supporting nearest-neighbour queries and construction from a point set.
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `add` | `(xg, total_site)` | — |
| `check` | `(total_site)` | — |
| `count` | `()` | — |
| `find_closest_n_point_list` | `(xg, n, total_site)` | — |
| `find_closest_point_list` | `(xg, total_site)` | — |
| `list` | `()` | — |
| `mk_with_point` | `(xg, range_sqr=None)` | classmethod |
| `mk_with_tree` | `(t0)` | classmethod |
| `try_add` | `(xg, total_site)` | — |

| Function | Signature | Module |
|---|---|---|
| `q.find_all_closest_n_point_list` | `(psel, n, ranking_func=None, rs=None)` | `qlat.psel_split` |
| `q.find_all_closest_n_point_list_ranking_func_default` | `(dis_sqr_list)` | `qlat.psel_split` |
| `q.find_all_closest_point_list` | `(psel, rs=None, is_parallel=True)` | `qlat.psel_split` |
| `q.find_closest_dis_sqr_for_psel_list` | `(psel_list, is_parallel=True)` | `qlat.psel_split` |
| `q.point_dis_sqr` | `(x, y, total_site)` | `qlat.psel_split` |
| `q.psel_split_n_that_increase_separation` | `(psel, num_piece, rs=None)` | `qlat.psel_split` |
| `q.psel_split_that_increase_separation` | `(psel, mode=None, rs=None)` | `qlat.psel_split` |
| `q.psel_split_that_increase_separation_closest` | `(psel, rs=None)` | `qlat.psel_split` |
| `q.psel_split_that_increase_separation_ranking` | `(psel, n, ranking_func=None, rs=None)` | `qlat.psel_split` |

(sec-2-16)=
### 2.16 MPI, distributed arrays and runtime control

Low-level MPI broadcast/reduce primitives, initialization/teardown, distributed NumPy arrays and lock/time-limit/shutdown helpers.

(cls-qlat-distarray)=
#### DistArray

- **Constructor:** `DistArray(*, comm=None)` (`inspect.signature`).
- **Module:** `qlat.mat_mpi`
- **Inheritance:** none (base is `object`)
- **Purpose:** Distributed NumPy array that partitions the first dimension across MPI ranks and supports arithmetic, transpose, matmul, trace and scatter/gather (module docstring).
- **Methods:** All public methods are defined on the class.

| Method | Signature | Origin/Notes |
|---|---|---|
| `conj` | `()` | — |
| `sum` | `(axis=None, *, keepdims=False)` | — |
| `sum_ref` | `(axis=None, *, keepdims=False)` | — |
| `transpose` | `(axes=None)` | — |
| `transpose2d` | `()` | — |
| `transpose2d_ref` | `()` | — |

| Function | Signature | Module |
|---|---|---|
| `q.all_gather_arr` | `(d_vec)` | `qlat.mat_mpi` |
| `q.bcast_py` | `(x, root=0, comm=None)` | `qlat.mat_mpi` |
| `q.d_matmul` | `(d_mat, d_vec)` | `qlat.mat_mpi` |
| `q.d_matmul_ref` | `(d_mat, d_vec)` | `qlat.mat_mpi` |
| `q.d_trace` | `(d_mat)` | `qlat.mat_mpi` |
| `q.d_trace_ref` | `(d_mat)` | `qlat.mat_mpi` |
| `q.gather_arr` | `(d_vec, root=0)` | `qlat.mat_mpi` |
| `q.get_mpi_comm` | `()` | `qlat.mat_mpi` |
| `q.scatter_arr` | `(vec, root=0, comm=None)` | `qlat.mat_mpi` |
| `q.set_mpi_comm` | `(comm)` | `qlat.mat_mpi` |
| `q.bcast_complex` | `(x, root=0)` | `qlat.mpi` |
| `q.bcast_double` | `(x, root=0)` | `qlat.mpi` |
| `q.bcast_lat_data` | `(ld, root=0)` | `qlat.mpi` |
| `q.bcast_lat_data_in_place` | `(ld, root=0)` | `qlat.mpi` |
| `q.bcast_long` | `(x, root=0)` | `qlat.mpi` |
| `q.begin` | `(id_node, size_node, color=0)` | `qlat.mpi` |
| `q.end` | `(is_preserving_cache=False)` | `qlat.mpi` |
| `q.get_coor_node` | `()` | `qlat.mpi` |
| `q.get_id_node_in_shuffle_list` | `()` | `qlat.mpi` |
| `q.get_id_node_list_for_shuffle` | `()` | `qlat.mpi` |
| `q.get_size_node` | `()` | `qlat.mpi` |
| `q.glb_sum_complex` | `(x)` | `qlat.mpi` |
| `q.glb_sum_double` | `(x)` | `qlat.mpi` |
| `q.glb_sum_lat_data` | `(ld)` | `qlat.mpi` |
| `q.glb_sum_lat_data_in_place` | `(ld)` | `qlat.mpi` |
| `q.glb_sum_long` | `(x)` | `qlat.mpi` |
| `qlat.mpi.is_initialized` † | `()` | `qlat.mpi` |
| `qlat.mpi.mpi_level_count` † | `()` | `qlat.mpi` |
| `q.begin_with_mpi` | `(size_node_list=None)` | `qlat.mpi_utils` |
| `q.end_with_mpi` | `(is_preserving_cache=False)` | `qlat.mpi_utils` |
| `q.get_comm` | `()` | `qlat.mpi_utils` |
| `q.get_mpi_chunk` | `(total_list, *, rng_state=None)` | `qlat.mpi_utils` |
| `q.glb_sum` | `(x)` | `qlat.mpi_utils` |
| `q.glb_sum_np` | `(x)` | `qlat.mpi_utils` |
| `q.is_initialized` | `()` | `qlat.mpi_utils` |
| `q.set_comm` | `(x)` | `qlat.mpi_utils` |
| `q.show_machine` | `()` | `qlat.mpi_utils` |
| `q.check_stop` | `(fn='stop.txt')` | `qlat.utils_io` |
| `q.check_time_limit` | `(budget=None)` | `qlat.utils_io` |
| `q.obtain_lock` | `(path)` | `qlat.utils_io` |
| `q.qquit` | `(msg)` | `qlat.utils_io` |
| `q.release_lock` | `()` | `qlat.utils_io` |

`q.is_initialized` is `qlat.mpi_utils.is_initialized`; `qlat.mpi.is_initialized` is a separate lower-level function. `qlat.utils_io` is a distinct Cython module from `qlat_utils.utils_io` (see the collision table above).

(sec-2-17)=
### 2.17 Legacy vector utilities (module-only)

Module-only Cython bindings to former `qlat/cqlat/vector_utils.cpp` routines; not exported at package top level.

| Function | Signature | Module |
|---|---|---|
| `qlat.vector_utils.corr_dat_create` † | `(filename, key_T, dimN, info='NONE')` | `qlat.vector_utils` |
| `qlat.vector_utils.corr_dat_info` † | `(filename, info='NONE')` | `qlat.vector_utils` |
| `qlat.vector_utils.diff_gauge` † | `(g0, g1)` | `qlat.vector_utils` |
| `qlat.vector_utils.diff_prop` † | `(p0, p1)` | `qlat.vector_utils` |
| `qlat.vector_utils.load_gwu_link` † | `(g0, path)` | `qlat.vector_utils` |
| `qlat.vector_utils.load_gwu_noiP` † | `(prop, path)` | `qlat.vector_utils` |
| `qlat.vector_utils.load_gwu_prop` † | `(prop, path)` | `qlat.vector_utils` |
| `qlat.vector_utils.load_qlat_link` † | `(g0, path)` | `qlat.vector_utils` |
| `qlat.vector_utils.local_sequential_source` † | `(res, src, tseq, gammai=-1)` | `qlat.vector_utils` |
| `qlat.vector_utils.make_point_prop` † | `(prop, sp=None)` | `qlat.vector_utils` |
| `qlat.vector_utils.make_volume_src` † | `(prop, seed=0, mix_color=0, mix_spin=0, tini=-1)` | `qlat.vector_utils` |
| `qlat.vector_utils.meson_corr` † | `(p0, p1, filename, g0, g1, tini=0, invmode=1, info='NONE', shift_end=1, mom=None)` | `qlat.vector_utils` |
| `qlat.vector_utils.prop4d_conj` † | `(prop, rotate=1)` | `qlat.vector_utils` |
| `qlat.vector_utils.prop4d_sink_gamma` † | `(prop, g0=0, Conj=0)` | `qlat.vector_utils` |
| `qlat.vector_utils.prop4d_src_gamma` † | `(prop, g0=0, Conj=0)` | `qlat.vector_utils` |
| `qlat.vector_utils.random_point_src` † | `(prop, seed=0)` | `qlat.vector_utils` |
| `qlat.vector_utils.save_gwu_noiP` † | `(prop, path)` | `qlat.vector_utils` |
| `qlat.vector_utils.save_gwu_prop` † | `(prop, path)` | `qlat.vector_utils` |
| `qlat.vector_utils.save_qlat_link` † | `(g0, path)` | `qlat.vector_utils` |

(sec-2-18)=
### 2.18 Package-level data and configuration

Curated non-callable public data exported by `qlat` itself (qlat-owned only; the 25 `qlat_utils`-origin data names at top level are documented in Section 1 (`qlat_utils`)). `qlat` has 49 non-callable public top-level names in total: 24 qlat-owned (below) + 25 `qlat_utils`-origin.

| Name | Value / kind | Origin module | Notes |
|---|---|---|---|
| `N_SHELLS_DEFAULT` | `14` | `qlat.cgfhmc` | Default number of Fourier shells in CGFHMC. |
| `SHELLS_FROZEN` | `(0, 1)` | `qlat.cgfhmc` | Shells frozen in the default CGFHMC schedule (their refresh period is forced to 0). |
| `SHELL_DEFINITION` | string | `qlat.cgfhmc` | Definition of the shell index from `\|k\|`. |
| `TK_DT` | `0.125` | `qlat.cgfhmc` | MD step grid used to round the measured `t_k` schedule. |
| `TK_MD_DEFAULT` | 14-tuple | `qlat.cgfhmc` | Default campaign `t_k` values used by `schedule_from_tk`. |
| `TK_PERIODS_DEFAULT` | `(0, 0, 9, 6, 5, 5, 4, 4, 4, 3, 3, 3, 3, 3)` | `qlat.cgfhmc` | Default per-shell refresh periods. |
| `TK_SOURCE` | string | `qlat.cgfhmc` | Provenance note for `TK_MD_DEFAULT`/`TK_PERIODS_DEFAULT`. |
| `default_run_flow_scale_params` | `{'step_size': 0.05, 'num_step': 400, 'is_spatial': False, 't_dir': 3, 'integrator_type': 'runge-kutta'}` | `qlat.flow_scale` | Default parameters for `run_flow_scale`. |
| `flow_time_default` | `0.0` | `qlat.flow_scale` | Default flow time (`gf_flow_scale`). |
| `integrator_type_default` | `'runge-kutta'` | `qlat.flow_scale` | Default flow integrator type. |
| `is_spatial_default` | `False` | `qlat.flow_scale` | Default spatial-flow flag. |
| `t_dir_default` | `3` | `qlat.flow_scale` | Default time direction. |
| `default_size_node_list` | list of `Coordinate` | `qlat.mpi_utils` | Default candidate node-size lists for `begin_with_mpi`. |
| `use_reference_implementation` | `False` | `qlat.mat_mpi` | Toggles reference implementations in `mat_mpi`. |
| `field_ctypes_complex` | list of `ElemType*` | `qlat.field_type_dict` (`qlat.c` re-export) | Element types used for complex fields. |
| `field_ctypes_double` | list of `ElemType*` | `qlat.field_type_dict` (`qlat.c` re-export) | Element types used for double fields. |
| `field_ctypes_float` | list of `ElemType*` | `qlat.field_type_dict` (`qlat.c` re-export) | Element types used for float fields. |
| `field_ctypes_long` | list of `ElemType*` | `qlat.field_type_dict` (`qlat.c` re-export) | Element types used for long fields. |
| `selected_field_type_dict` | empty `dict` (`{}`) | `qlat.field_type_dict` | Legacy compatibility container; no concrete `SelectedField{T}` classes exist. |
| `selected_points_type_dict` | empty `dict` (`{}`) | `qlat.field_type_dict` | Legacy compatibility container; no concrete `SelectedPoints{T}` classes exist. |
| `cache_inv` | `Cache` (runtime state) | `qlat.inverter` (`qlat.c` re-export) | Exported runtime cache used by the inverter code; not a configuration constant. |
| `comm` | `None` initially (runtime state) | `qlat.mpi_utils` | Exported MPI communicator slot set by `set_comm`; not a configuration constant. |
| `mpi_comm` | `None` initially (runtime state) | `qlat.mat_mpi` | Exported MPI communicator slot set by `set_mpi_comm`; not a configuration constant. |
| `obtained_lock_history_list` | list (runtime state) | `qlat.utils_io` (`qlat.c` re-export) | Exported lock-acquisition history used by `obtain_lock`; not a configuration constant. |

**Module-only data.** `qlat.field_type_dict.__all__` has 8 data names: the six names above (`selected_field_type_dict`, `selected_points_type_dict`, `field_ctypes_complex`, `field_ctypes_double`, `field_ctypes_float`, `field_ctypes_long`) plus two module-only names: `field_ctypes_char` (list `[ElemTypeChar, ElemTypeInt8t]`) and `field_type_dict` (an empty legacy `{}` container; the other two registries are also empty). Access the latter two as `qlat.field_type_dict.field_ctypes_char` and `qlat.field_type_dict.field_type_dict`; the top-level attribute `qlat.field_type_dict` is the submodule (the imported module binds over the dict of the same name).

(sec-2-19)=
### 2.19 Module index

All 53 installed public `qlat` submodules (excluding `__main__` and `tempita`). Section numbers point to the group(s) where their public functions/classes are documented.

| Module | Section(s) | Public definitions | Notes |
|---|---|---|---|
| `qlat.c` | — | 0 functions, 0 classes | API aggregator/extension loader; `__all__` = 203 top-level names (172 functions, 26 classes, 5 data); defines no callables of its own. |
| `qlat.cgfhmc` | 2.10 | 19 functions, 0 classes | — |
| `qlat.contract_field` | 2.11 | 1 function, 0 classes | — |
| `qlat.contract_hvp` | 2.11 | 1 function, 0 classes | — |
| `qlat.contract_pion` | 2.11 | 1 function, 0 classes | — |
| `qlat.fermion_action` | 2.8 | 6 functions, 1 class | — |
| `qlat.field_analysis` | 2.4 | 9 functions, 0 classes | — |
| `qlat.field_base` | 2.2 | 0 functions, 3 classes | — |
| `qlat.field_base_utils` | 2.2, 2.4 | 14 functions, 0 classes | — |
| `qlat.field_double` | 2.4 | 9 functions, 0 classes | — |
| `qlat.field_selection` | 2.3 | 4 functions, 3 classes | — |
| `qlat.field_truncation` | 2.4 | 10 functions, 0 classes | — |
| `qlat.field_type_dict` | — | 0 functions, 0 classes | Data registries; `__all__` = 8 data names (see §2.18). |
| `qlat.field_types` | 2.2 | 0 functions, 1 class (`Field`) | Generic handle; no generated per-element classes. |
| `qlat.field_utils` | 2.3, 2.4 | 12 functions, 2 classes | — |
| `qlat.field_utils_utils` | 2.3, 2.4 | 9 functions, 1 class | — |
| `qlat.fields_io` | 2.5 | 8 functions, 3 classes | — |
| `qlat.fields_io_utils` | 2.5 | 2 functions, 0 classes | — |
| `qlat.flow_scale` | 2.7 | 6 functions, 0 classes | — |
| `qlat.fthmc` | 2.8 | 9 functions, 1 class | — |
| `qlat.gauge_action` | 2.6 | 0 functions, 1 class | — |
| `qlat.gauge_fixing` | 2.6 | 6 functions, 0 classes | — |
| `qlat.geometry` | 2.1 | 2 functions, 1 class | — |
| `qlat.hlbl_contract` | 2.11 | 7 functions, 1 class | — |
| `qlat.hmc` | 2.9 | 19 functions, 1 class | — |
| `qlat.hmc_stats` | 2.9 | 4 functions, 0 classes | — |
| `qlat.hmc_utils` | 2.9 | 4 functions, 0 classes | — |
| `qlat.instanton_map` | 2.14 | 15 functions, 1 class | — |
| `qlat.inverter` | 2.13 | 7 functions, 2 classes | — |
| `qlat.inverter_utils` | 2.13 | 0 functions, 3 classes | — |
| `qlat.mat_mpi` | 2.16 | 10 functions, 1 class | — |
| `qlat.mpi` | 2.16 | 18 functions, 0 classes | — |
| `qlat.mpi_utils` | 2.16 | 9 functions, 0 classes | — |
| `qlat.muon_line` | 2.12 | 12 functions, 0 classes | — |
| `qlat.propagator` | 2.11 | 26 functions, 5 classes | — |
| `qlat.propagator_utils` | 2.11 | 3 functions, 0 classes | — |
| `qlat.psel_split` | 2.15 | 9 functions, 2 classes | — |
| `qlat.qcd` | 2.6 | 15 functions, 2 classes | — |
| `qlat.qcd_utils` | 2.6 | 3 functions, 0 classes | — |
| `qlat.qm_action` | 2.8 | 17 functions, 1 class | — |
| `qlat.scalar_action` | 2.8 | 4 functions, 1 class | — |
| `qlat.scalar_action_utils` | 2.8 | 2 functions, 0 classes | — |
| `qlat.selected_field_types` | 2.2 | 0 functions, 1 class (`SelectedField`) | Generic handle; no generated per-element classes. |
| `qlat.selected_points_io` | 2.5 | 2 functions, 0 classes | — |
| `qlat.selected_points_types` | 2.2 | 0 functions, 1 class (`SelectedPoints`) | Generic handle; no generated per-element classes. |
| `qlat.smear` | 2.7 | 8 functions, 0 classes | — |
| `qlat.smear_prop` | 2.7 | 4 functions, 0 classes | `__all__` = 1 name (`prop_spatial_smear`) |
| `qlat.topology` | 2.6 | 7 functions, 0 classes | — |
| `qlat.topology_utils` | 2.6 | 3 functions, 0 classes | — |
| `qlat.utils_io` | 2.16 | 5 functions, 0 classes | — |
| `qlat.vector_utils` | 2.17 | 19 functions, 0 classes | — |
| `qlat.wilson_flow` | 2.7 | 14 functions, 0 classes | — |
| `qlat.wilson_flow_utils` | 2.7 | 1 function, 0 classes | — |

(pkg-qlat-ref)=
## 3. qlat_ref

`qlat_ref` is the pure-NumPy reference package (version 1.22) used to
cross-check the parts of `qlat` that need an independent implementation:
lattice geometry and coordinates, colour-matrix algebra, gauge/fermion-free
field types, gauge fixing and functionals, the gauge action, smearing,
Wilson flow, the SHA-256 `RngState`, pure-gauge HMC and Canonical
Gauge-Fixed HMC (CGFHMC).  It depends only on NumPy, is single-process (no
MPI), and re-exports its qlat-parity surface from the package top level.

- **Source of truth for this section:** runtime introspection of the installed
  `qlat_ref` in `result-py-local` (Python 3.14.10, package 1.22) plus the
  byte-identical workspace source in `qlat-ref/qlat_ref/`; descriptions come
  from the module/class/function docstrings and `docs/qlat-ref/*.md`.
- **Top-level export rule:** `qlat_ref.__all__` has 96 entries: 10 classes,
  71 function exports (70 ordinary functions plus the explicitly exported
  underscore name `_fix_gauge`), 14 module objects, and the constant `NC`.
  Every callable is also reachable through its topic module.
- **Listing convention:** each function/class is listed **once** under its
  canonical defining module.  Re-exports in other modules (including the
  historical `qlat_ref.gauge` facade) are noted as aliases, not counted as
  additional APIs.  Signatures are shown exactly as
  `inspect.signature()` returns them (keyword-only markers `*`, defaults,
  and `*args` preserved).  Private/dunder methods are excluded from method
  rows; user-facing operators are noted under each class.  `qlat_ref.tests`
  is a historical test shim and is not part of the public API.

**Module layout** (all 14 module names are in `qlat_ref.__all__`):

| Module | Contents |
|---|---|
| `qlat_ref.base` | `Coordinate`, `Geometry`, `NC`, `get_dirs`, `get_total_site` |
| `qlat_ref.mat` | `ColorMatrix`, matrix algebra, unitarity checks, deterministic `SU(3)` fields |
| `qlat_ref.field` | `FieldColorMatrix`, `FieldRealD`, `GaugeField`, `GaugeTransform`, `GaugeMomentum`, array bridge, gauge actions |
| `qlat_ref.observables` | functionals, divergences, Coulomb slices, typed unitarity check |
| `qlat_ref.gauge_fixing` | Landau/Coulomb gauge-fixing drivers and the shared `_fix_gauge` core |
| `qlat_ref.gauge_action` | `GaugeAction`, `get_gauge_action` |
| `qlat_ref.rng` | `RngState` and its module-only helpers |
| `qlat_ref.hmc` | pure-gauge HMC building blocks |
| `qlat_ref.hmc_utils` | pure-gauge HMC trajectory drivers |
| `qlat_ref.smear` | SU(3) projection, APE, spatial APE and HYP smearing |
| `qlat_ref.wilson_flow` | stout smearing, Wilson-flow step and energy density |
| `qlat_ref.wilson_flow_utils` | in-place Wilson-flow driver |
| `qlat_ref.cgfhmc` | Canonical Gauge-Fixed HMC, `c(k)` fields and schedules |
| `qlat_ref.gauge` | historical gauge-only facade (re-exports plus defaulted accessors) |


(sec-3-1)=
### 3.1 Lattice coordinates, geometry and constants

Shared conventions and the two lattice value types: the colour dimension
`NC = 3` (defined in `qlat_ref.base` and re-exported at top level), the
four-dimensional integer `Coordinate`, the single-process lattice `Geometry`,
and the shape/direction helpers `get_total_site` and `get_dirs`.  In link
fields direction `0=x`, `1=y`, `2=z`, `3=t`; component 3 is time throughout
the package, and the spatial direction set is `(0, 1, 2)`.

| Function | Signature | Module |
|---|---|---|
| `get_total_site` | `(shape)` | `qlat_ref.base` |
| `get_dirs` | `(dirs=None)` | `qlat_ref.base` |

- `get_total_site(shape)` accepts a 6-tuple (site/field shape) or a
  7-tuple link/momentum shape and returns the `total_site` tuple; other
  shapes raise `ValueError`.
- `get_dirs(dirs=None)` returns `(0, 1, 2, 3)` for `None` (Landau) or the
  validated tuple of explicit directions (for example `(0, 1, 2)` for
  Coulomb); empty, repeated or out-of-range directions raise `ValueError`.

(cls-qlat-ref-coordinate)=
#### Coordinate

- **Constructor:** `Coordinate(x=None)` (all-zero when `x is None`; otherwise from a `Coordinate`, list/tuple or shape-`(4,)` array).
- **Module:** `qlat_ref.base`
- **Base class(es):** none (standalone class).
- **Purpose:** A 4-component integer lattice coordinate; mirrors `qlat_utils.coordinate.Coordinate`.
- **Public attributes:** none public; the components live in the private slot `_x`.
- **Operators / dunders (not method rows):** `__add__`/`__sub__`/`__mul__` (with `__rmul__`)/`__mod__`/`__floordiv__`/`__neg__`/`__pos__`, `__getitem__`/`__setitem__`, `__len__`, `__iter__`, `__bool__`, `__imatmul__` (`@=`), `__eq__`/`__hash__`, `__copy__`/`__deepcopy__`, `__repr__`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | own — returns a copy; `is_copying_data=False` gives zeros |
| `from_index` | `(self, index, size)` | own — set from flat index in lattice `size` |
| `from_list` | `(self, x)` | own — set from a length-4 list/tuple/array |
| `r_sqr` | `(self)` | own — spatial distance squared `x0^2+x1^2+x2^2` |
| `spatial_volume` | `(self)` | own — product of the first three components |
| `sqr` | `(self)` | own — sum of component squares |
| `to_index` | `(self, size)` | own — flat index in lattice `size` |
| `to_list` | `(self)` | own — 4-component list |
| `to_numpy` | `(self)` | own — `int32` NumPy array |
| `to_tuple` | `(self)` | own — 4-component tuple |
| `volume` | `(self)` | own — product of all four components |

(cls-qlat-ref-geometry)=
#### Geometry

- **Constructor:** `Geometry(*args)`; accepted forms are `Geometry()` (uninitialized/empty), `Geometry(total_site)`, `Geometry(id_node, size_node, node_site)` and `Geometry(coor_node, size_node, node_site)`, with lattice-size arguments as `Coordinate` for the 1- and 3-argument forms.
- **Module:** `qlat_ref.base`
- **Base class(es):** none (standalone class).
- **Purpose:** Lattice geometry: total/local lattice size, node decomposition, halo expansion and even/odd partition; single-process.
- **Public attributes:** read-only properties: `total_site`, `total_volume`, `spatial_volume`, `local_site`, `local_volume`, `local_volume_expanded`, `eo`, `expansion_left`, `expansion_right`, `id_node`, `num_node`, `coor_node`, `size_node`, `node_site`, `is_only_local`.
- **Operators / dunders (not method rows):** `__imatmul__` (`@=`), `__eq__`, `__str__`/`__repr__`, `__copy__`/`__deepcopy__`, pickling (`__getstate__`/`__setstate__`).

| Method | Signature | Origin/Notes |
|---|---|---|
| `coordinate_from_index` | `(self, index)` | own — flat local index -> local coordinate (empty geometry returns zero coordinate) |
| `coordinate_g_from_l` | `(self, xl)` | own — local -> global coordinate |
| `coordinate_l_from_g` | `(self, xg)` | own — global -> local coordinate |
| `copy` | `(self, is_copying_data=True)` | own — returns copy; `is_copying_data=False` gives `Geometry()` |
| `g_coordinate_from_index` | `(self, index)` | own — flat local index -> global coordinate |
| `index_from_coordinate` | `(self, xl)` | own — local coordinate -> flat local index (single-node axes wrap modulo `node_site`) |
| `index_from_g_coordinate` | `(self, xg)` | own — global coordinate -> flat local index |
| `is_local` | `(self, xl)` | own — whether `xl` is locally owned (single-process `size_node == 1` axes always pass) |
| `is_local_xg` | `(self, xg)` | own — whether global coordinate `xg` is inside the local volume |
| `show` | `(self)` | own — one-line `Geometry(...)` representation |
| `xg_arr` | `(self)` | own — `(local_volume, 4)` global coordinates of local sites |

Single-process node quantities: `id_node == 0`, `coor_node` is the zero
`Coordinate`, `num_node == 1` and `node_site == total_site` for a
non-degenerate geometry; the empty `Geometry()` is zero-sized but safe
(`num_node == 0`, `is_only_local == False`, zero `Coordinate`s for the site
fields, zero volumes, zero coordinate from `coordinate_from_index`).
`total_site` is ordered `(Lx, Ly, Lz, Lt)`; the field buffer and link-array
conventions are described in the next group.


(sec-3-2)=
### 3.2 Colour-matrix algebra and unitarity helpers

The `3 x 3` colour-matrix type and the pure-array matrix helpers built from
it: adjoint, anti-Hermitian traceless projection, truncated matrix
exponential, Gram-Schmidt unitarization, unitarity error/predicate and a
deterministic random `SU(3)` field.  The helpers act on plain NumPy arrays
whose last two axes are the colour axes, so they apply equally to a single
matrix, a site field and a link field.

| Function | Signature | Module |
|---|---|---|
| `get_matrix_adjoint` | `(a)` | `qlat_ref.mat` |
| `get_traceless_antihermitian_part` | `(a)` | `qlat_ref.mat` |
| `get_su3_exp` | `(h, *, max_order=20)` | `qlat_ref.mat` |
| `get_unitarized` | `(m)` | `qlat_ref.mat` |
| `get_unitarity_error` | `(gf)` | `qlat_ref.mat` |
| `check_unitarity` | `(gf, *, eps=1e-12)` | `qlat_ref.mat` |
| `get_random_su3_field` | `(shape, *, seed=0, scale=1.0)` | `qlat_ref.mat` |

- `get_matrix_adjoint(a)` is `a^dagger` over the last two axes;
  `get_traceless_antihermitian_part(a)` is
  `(a - a^dagger)/2` with its trace removed.
- `get_su3_exp(h, *, max_order=20)` uses the same truncated Taylor (Horner)
  recurrence as qlat's `make_matrix_exp`; `get_unitarized(m)` is the row
  Gram-Schmidt projection onto `SU(3)`.
- `get_unitarity_error(gf)` accepts any field of matrices (a `ColorMatrix`, a
  site/link field, a plain array) and returns `max |U U^dagger - 1|`;
  `check_unitarity(gf, *, eps=1e-12)` is
  `get_unitarity_error(gf) <= eps`.  The strict, qlat-identical typed
  contract is `qlat_ref.observables.get_unitarity_error_typed` (see gauge
  functionals).
- `get_random_su3_field(shape, *, seed=0, scale=1.0)` is a deterministic
  fixture: eight Gaussian coefficients per site are exponentiated into an
  `SU(3)` field (`scale=0.0` is the unit field); it is not a bit-compatible
  reproduction of qlat's RNG, and is exported as a documented `qlat_ref`
  extra.

(cls-qlat-ref-colormatrix)=
#### ColorMatrix

- **Constructor:** `ColorMatrix(*args)`; positional arguments are accepted and ignored — the matrix always starts zeroed.
- **Module:** `qlat_ref.mat`
- **Base class(es):** none (standalone class).
- **Purpose:** A `3 x 3` complex colour matrix; mirrors `qlat_utils.mat.ColorMatrix`.
- **Public attributes:** none public; `np.asarray(m)` exposes the internal `(3, 3)` `complex128` buffer as a zero-copy view.
- **Operators / dunders (not method rows):** `__array__` buffer protocol (`np.array` copies), `__getitem__`/`__setitem__`, `__add__`/`__sub__`/`__mul__` with `__iadd__`/`__isub__`/`__imul__`/`__rmul__`, `__imatmul__` (`@=`), `__eq__`/`__ne__`, copy/deepcopy, pickling; `__array_ufunc__` returns `NotImplemented` so reflected scalar multiplication wins over NumPy.

| Method | Signature | Origin/Notes |
|---|---|---|
| `adjoint` | `(self)` | own — new conjugate transpose |
| `conjugate` | `(self)` | own — new element-wise conjugate |
| `copy` | `(self, is_copying_data=True)` | own — copy; `is_copying_data=False` gives zeros |
| `qnorm` | `(self)` | own — `sum abs(m[i,j])**2` |
| `set_zero` | `(self)` | own — in place |
| `transpose` | `(self)` | own — new transpose, no conjugation |

`ColorMatrix._from_array(arr)` is an internal private constructor helper, not
part of the public interface.


(sec-3-3)=
### 3.3 Field types and the NumPy array bridge

The five pure-NumPy field types plus the documented array bridge, gauge
transformation actions and deterministic field fixtures.  A colour-matrix
field stores a C-contiguous `(local_volume, multiplicity, NC, NC)` `complex128`
buffer with the flat local site index on axis 0; `FieldRealD` stores
`(local_volume, multiplicity)` `float64`.  `np.asarray(field)` is a zero-copy
view of the internal buffer (writes through to the field) while
`np.array(field)`/`field.copy()` are genuine copies.

| Function | Signature | Module |
|---|---|---|
| `get_array_from_field` | `(gf)` | `qlat_ref.field` |
| `get_field_from_array` | `(arr, geo=None)` | `qlat_ref.field` |
| `get_link_array` | `(gf)` | `qlat_ref.observables` |
| `get_site_array` | `(gf)` | `qlat_ref.observables` |
| `get_unit_gauge_field` | `(total_site)` | `qlat_ref.field` |
| `get_random_gauge_field` | `(total_site, *, seed=0, scale=1.0)` | `qlat_ref.field` |
| `get_random_gauge_transform` | `(total_site, *, seed=0, scale=0.3)` | `qlat_ref.field` |
| `apply_gauge_transform` | `(U, g)` | `qlat_ref.field` |
| `apply_gauge_transform_to_momentum` | `(P, g, is_dagger=False)` | `qlat_ref.field` |
| `gm_apply_gauge_transformation` | `(gm, gt, is_dagger=False)` | `qlat_ref.field` |

- `get_array_from_field(gf)` returns the `(4, Nt, Nx, Ny, Nz, NC, NC)` link
  array of a `GaugeField`, `GaugeMomentum` or plain buffer-shaped array;
  `get_field_from_array(arr, geo=None)` is the inverse and builds a new
  `GaugeField` (`geo` may be omitted and is then built from the array shape).
  `get_link_array(gf)` and `get_site_array(gf)` are the corresponding
  reconcilers for a link field and a site field (`GaugeTransform`), defined
  in `qlat_ref.observables` and re-exported by the facade.
- The array bridge's conversions expand the flat local site index into the
  four lattice axes (first coordinate fastest) and move the multiplicity axis:
  `get_field_from_array` does
  `np.moveaxis(arr, 0, -3).reshape((local_volume, 4, NC, NC), order='F')`,
  and `get_array_from_field` reshapes with `order='F'` into
  `total_site + (multiplicity, NC, NC)` and then moves the multiplicity axis
  to the front.  The documented link and site layouts are
  `(4, Nt, Nx, Ny, Nz, NC, NC)` and `(Nt, Nx, Ny, Nz, NC, NC)`.
- `get_unit_gauge_field(total_site)` returns the unit field array;
  `get_random_gauge_field(total_site, *, seed=0, scale=1.0)` and
  `get_random_gauge_transform(total_site, *, seed=0, scale=0.3)` are
  deterministic fixtures (the transform uses default `scale=0.3`), not
  bit-compatible with qlat's RNG.
- `apply_gauge_transform(U, g)` computes
  `U^g_mu(x) = g(x) U_mu(x) g(x + mu)^dagger`;
  `apply_gauge_transform_to_momentum(P, g, is_dagger=False)` applies the
  same-site action `g P g^dagger` (or the inverse `g^dagger P g` with
  `is_dagger=True`) with no shift.
- `gm_apply_gauge_transformation(gm, gt, is_dagger=False)` returns a new
  `GaugeMomentum` with the same-site adjoint action; it is defined in
  `qlat_ref.field` and re-exported unchanged by `qlat_ref.hmc` (and the
  `qlat_ref.gauge` facade).  The `GaugeField`/`GaugeTransform`/`GaugeMomentum`
  `*` operators are documented in their class blocks.

(cls-qlat-ref-fieldcolormatrix)=
#### FieldColorMatrix

- **Constructor:** `FieldColorMatrix(*args)`; the source parses positional `(geo, multiplicity)` — `args[0]` is `geo` (default `None`) and `args[1]` is `multiplicity` (default the class attribute `_MULTIPLICITY`, `0` for this base and `4`/`1`/`4` for `GaugeField`/`GaugeTransform`/`GaugeMomentum`).
- **Module:** `qlat_ref.field`
- **Base class(es):** none (base class).
- **Purpose:** A lattice field of `NC x NC` complex matrices, one per site and multiplicity slot; base class of the gauge field types.
- **Public attributes:** read-only properties: `geo`, `total_site`, `n_sites`, `multiplicity`, `sizeof_m` (`NC * NC * 16`).
- **Operators / dunders (not method rows):** `__array__` (zero-copy `np.asarray` buffer; `np.array` copies), `__imatmul__` (`@=`), `__len__`, `__getitem__`/`__setitem__`, `__repr__`, copy/deepcopy, pickling (`__getstate__`/`__setstate__`).

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | own — copy; `is_copying_data=False` gives an empty object |
| `glb_sum` | `(self)` | own — sum over local (== global) sites -> `(multiplicity, NC, NC)` array |
| `init_from_geo` | `(self, geo=None, multiplicity=0)` | own — (re)initialize on geometry; `multiplicity=0` keeps the current multiplicity |
| `qnorm` | `(self)` | own — total `sum abs(f)**2` |
| `qnorm_field` | `(self)` | own — per-site norm `(local_volume,)` array |
| `set_rand` | `(self, rng, upper=1.0, lower=0.0)` | own — uniform real/imaginary parts; public argument order `(rng, upper=1.0, lower=0.0)` |
| `set_rand_g` | `(self, rng, center=0.0, sigma=1.0)` | own — Gaussian real/imaginary parts |
| `set_unit` | `(self, coef=1.0)` | own — set every per-site matrix to `coef * 1` in place |
| `set_zero` | `(self)` | own — in place |
| `show_geo` | `(self)` | own — geometry `repr` helper (qlat_ref-only extra) |
| `swap` | `(self, f1)` | own — swap data, geometry and multiplicity with another field |

(cls-qlat-ref-fieldreald)=
#### FieldRealD

- **Constructor:** `FieldRealD(geo=None, multiplicity=1)` (default multiplicity 1; `sizeof_m == 8`).
- **Module:** `qlat_ref.field`
- **Base class(es):** none (standalone class).
- **Purpose:** A real-double site field (`float64`), one value per site and multiplicity slot; the type returned by `gf_energy_density_field`.
- **Public attributes:** read-only properties: `geo`, `total_site`, `n_sites`, `multiplicity`, `sizeof_m`.
- **Operators / dunders (not method rows):** `__array__` (zero-copy `np.asarray` buffer; `np.array` copies), `__imatmul__` (`@=`), `__len__`, `__getitem__`/`__setitem__`, `__repr__`, copy/deepcopy, pickling (`__getstate__`/`__setstate__`).

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | own — copy; `is_copying_data=False` gives an empty object |
| `glb_sum` | `(self)` | own — `(multiplicity,)` NumPy sum over sites |
| `init_from_geo` | `(self, geo=None, multiplicity=0)` | own — (re)initialize on geometry; `multiplicity=0` keeps the current multiplicity |
| `qnorm` | `(self)` | own — `sum f[x,m]^2` |
| `set_unit` | `(self, coef=1.0)` | own — set every element to `coef` in place |
| `set_zero` | `(self)` | own — in place |

(cls-qlat-ref-gaugefield)=
#### GaugeField

- **Constructor:** `GaugeField(geo=None, multiplicity=4)` (a multiplicity other than 4 raises `ValueError`).
- **Module:** `qlat_ref.field`
- **Base class(es):** `FieldColorMatrix`.
- **Purpose:** A lattice gauge field: one `SU(3)` matrix per site and link direction (multiplicity 4); subclasses `FieldColorMatrix`.
- **Public attributes:** inherits read-only properties `geo`, `total_site`, `n_sites`, `multiplicity`, `sizeof_m` from `FieldColorMatrix`.
- **Operators / dunders (not method rows):** inherits `FieldColorMatrix` buffer/`@=`/indexing operators; no additional dunders.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | inherited from `FieldColorMatrix` |
| `glb_sum` | `(self)` | inherited from `FieldColorMatrix` |
| `init_from_geo` | `(self, geo=None, multiplicity=0)` | inherited from `FieldColorMatrix` |
| `link_trace` | `(self)` | own — average `Tr U_mu(x) / NC` |
| `load` | `(self, path)` | own — load NERSC `4D_SU3_GAUGE` file; raises `OSError` on checksum/CRC mismatch |
| `plaq` | `(self)` | own — average plaquette |
| `qnorm` | `(self)` | inherited from `FieldColorMatrix` |
| `qnorm_field` | `(self)` | inherited from `FieldColorMatrix` |
| `save` | `(self, path)` | own — save NERSC `4D_SU3_GAUGE` file; returns file size |
| `set_rand` | `(self, rng, sigma=0.5, n_step=1)` | own — override: random `SU(3)` links; `sigma=0.5`, `n_step=1` |
| `set_rand_g` | `(self, rng, center=0.0, sigma=1.0)` | inherited from `FieldColorMatrix` |
| `set_unit` | `(self, coef=1.0)` | inherited from `FieldColorMatrix` |
| `set_zero` | `(self)` | inherited from `FieldColorMatrix` |
| `show_geo` | `(self)` | inherited from `FieldColorMatrix` |
| `su_projection` | `(self, tolerance=1e-08)` | own — in-place trace-maximizing SU(3) projection; `tolerance` is a trace-gain threshold; `RuntimeError` on non-convergence |
| `swap` | `(self, f1)` | inherited from `FieldColorMatrix` |
| `twist_boundary_at_boundary` | `(self, lmom=-0.5, mu=3)` | own — multiply far-boundary links in direction `mu` by `exp(2i pi lmom)` in place |
| `unitarize` | `(self)` | own — in-place Gram-Schmidt unitarization |

(cls-qlat-ref-gaugetransform)=
#### GaugeTransform

- **Constructor:** `GaugeTransform(geo=None, multiplicity=1)` (a multiplicity other than 1 raises `ValueError`).
- **Module:** `qlat_ref.field`
- **Base class(es):** `FieldColorMatrix`.
- **Purpose:** A gauge transformation: one `SU(3)` matrix per site (multiplicity 1); subclasses `FieldColorMatrix`.
- **Public attributes:** inherits read-only properties `geo`, `total_site`, `n_sites`, `multiplicity`, `sizeof_m` from `FieldColorMatrix`.
- **Operators / dunders (not method rows):** `__mul__`: `gt * gt` composes as `t = t1 * t0` (right operand acts first), `gt * gf` transforms links by `U_mu(x) -> gt(x) U_mu(x) gt(x + mu)^dagger`, `gt * gm` acts on a momentum at the same site, and a list/tuple is mapped element-wise; inherits `FieldColorMatrix` buffer/`@=`/indexing operators.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | inherited from `FieldColorMatrix` |
| `glb_sum` | `(self)` | inherited from `FieldColorMatrix` |
| `init_from_geo` | `(self, geo=None, multiplicity=0)` | inherited from `FieldColorMatrix` |
| `inv` | `(self)` | own — site-wise adjoint (inverse) as a new `GaugeTransform` |
| `load` | `(self, path)` | own — load generic double-precision field format; raises `OSError` on CRC mismatch |
| `qnorm` | `(self)` | inherited from `FieldColorMatrix` |
| `qnorm_field` | `(self)` | inherited from `FieldColorMatrix` |
| `save` | `(self, path)` | own — save generic double-precision field format; returns file size |
| `set_rand` | `(self, rng, sigma=0.5, n_step=1)` | own — random `SU(3)` transformations; `sigma=0.5`, `n_step=1` |
| `set_rand_g` | `(self, rng, center=0.0, sigma=1.0)` | inherited from `FieldColorMatrix` |
| `set_unit` | `(self, coef=1.0)` | inherited from `FieldColorMatrix` |
| `set_zero` | `(self)` | inherited from `FieldColorMatrix` |
| `show_geo` | `(self)` | inherited from `FieldColorMatrix` |
| `swap` | `(self, f1)` | inherited from `FieldColorMatrix` |
| `unitarize` | `(self)` | own — in-place Gram-Schmidt unitarization |

(cls-qlat-ref-gaugemomentum)=
#### GaugeMomentum

- **Constructor:** `GaugeMomentum(geo=None)` (multiplicity is fixed to 4).
- **Module:** `qlat_ref.field`
- **Base class(es):** `FieldColorMatrix`.
- **Purpose:** The conjugate momentum of a gauge field: one anti-Hermitian `3 x 3` matrix per site and link direction (multiplicity 4); subclasses `FieldColorMatrix`.
- **Public attributes:** inherits read-only properties `geo`, `total_site`, `n_sites`, `multiplicity`, `sizeof_m` from `FieldColorMatrix`.
- **Operators / dunders (not method rows):** `__rmul__` supports the `gt * gm` sugar (same-site action via `gm_apply_gauge_transformation`); inherits `FieldColorMatrix` buffer/`@=`/indexing operators.

| Method | Signature | Origin/Notes |
|---|---|---|
| `copy` | `(self, is_copying_data=True)` | inherited from `FieldColorMatrix` |
| `glb_sum` | `(self)` | inherited from `FieldColorMatrix` |
| `init_from_geo` | `(self, geo=None, multiplicity=0)` | inherited from `FieldColorMatrix` |
| `qnorm` | `(self)` | inherited from `FieldColorMatrix` |
| `qnorm_field` | `(self)` | inherited from `FieldColorMatrix` |
| `set_rand` | `(self, rng, sigma=1.0)` | own — Gaussian anti-Hermitian matrices, `sigma=1.0`, in place |
| `set_rand_fa` | `(self, mf, rng)` | own — random anti-Hermitian matrices scaled per site by `sqrt(mf[x])`; `+inf` zeroes the site |
| `set_rand_g` | `(self, rng, center=0.0, sigma=1.0)` | inherited from `FieldColorMatrix` |
| `set_unit` | `(self, coef=1.0)` | inherited from `FieldColorMatrix` |
| `set_zero` | `(self)` | inherited from `FieldColorMatrix` |
| `show_geo` | `(self)` | inherited from `FieldColorMatrix` |
| `swap` | `(self, f1)` | inherited from `FieldColorMatrix` |

Class notes: `FieldColorMatrix.copy()`/the other fields copy via
`type(self)()` and `@=`, so a copy of a subclass is a subclass instance.
`FieldRealD` implements only the qlat-parity subset (no I/O, random fill,
selection or `qnorm_field` helpers).  `FieldColorMatrix.glb_sum()` sums over
local (== global) sites and returns a `(multiplicity, NC, NC)` array;
`FieldRealD.glb_sum()` returns a `(multiplicity,)` NumPy array (qlat returns
a one-point generic `qlat.SelectedPoints` with `ElemTypeRealD`, a declared
deviation).  Pickling state is
the buffer plus geometry/multiplicity.  `GaugeField.save`/`load` use the
standard NERSC `4D_SU3_GAUGE` format: `load` rebuilds the third row via
Gram-Schmidt unitarization and raises `OSError` on a `CHECKSUM`/`CRC32HASH`
mismatch (qlat warns and continues); `GaugeTransform.save`/`load` use the
generic double-precision field format with a `field_crc32` check.  Both
`save` methods return the byte size written; `load` methods return the byte
count read.  `GaugeField.plaq()` and `link_trace()` return the average
plaquette and average `Tr U_mu / NC`; `twist_boundary_at_boundary` applies
the boundary phase at the far boundary in direction `mu`.


(sec-3-4)=
### 3.4 Gauge functionals, gauge fixing and convergence monitors

The normalized gauge functional, local gradient and staple sum, RMS
divergences, per-time-slice Coulomb monitors, the typed unitarity entry
point, and the plain local steepest-descent Landau/Coulomb gauge-fixing
drivers.  All inputs accept either a `GaugeField` or a plain
`(4, Nt, Nx, Ny, Nz, NC, NC)` link array except
`get_unitarity_error_typed(gf)`, which accepts only a `GaugeField` or a
`GaugeTransform` and raises `TypeError` for anything else.  Landau gauge
uses all four directions; Coulomb gauge uses the spatial directions
`(0, 1, 2)` because component 3 is time.

| Function | Signature | Module |
|---|---|---|
| `get_staple_sum` | `(gf, dirs=None)` | `qlat_ref.field` |
| `get_local_gauge_gradient` | `(gf, dirs=None)` | `qlat_ref.field` |
| `get_gauge_functional` | `(gf, dirs)` | `qlat_ref.observables` |
| `get_gauge_divergence` | `(gf, dirs)` | `qlat_ref.observables` |
| `get_divergence_from_gradient` | `(D)` | `qlat_ref.observables` |
| `get_coulomb_functional_list` | `(U)` | `qlat_ref.observables` |
| `get_coulomb_divergence_list` | `(U)` | `qlat_ref.observables` |
| `get_unitarity_error_typed` | `(gf)` | `qlat_ref.observables` |
| `fix_gauge` | `(gf, dirs, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` | `qlat_ref.gauge_fixing` |
| `fix_landau_gauge` | `(gf, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` | `qlat_ref.gauge_fixing` |
| `fix_coulomb_gauge` | `(gf, max_iter=10000, eps=1e-10, alpha=0.1, verbose=False, check_every=10)` | `qlat_ref.gauge_fixing` |
| `_fix_gauge` | `(U, *, dirs, gauge_name, max_iter, eps, alpha, verbose, check_every=10)` | `qlat_ref.gauge_fixing` |

- **Functionals and divergences:** `get_gauge_functional(gf, dirs)` returns
  `sum_{x, mu in dirs} Re Tr U_mu(x) / (V * len(dirs) * NC)`;
  `get_gauge_divergence(gf, dirs)` is the RMS divergence `theta` from the
  local gradient; `get_divergence_from_gradient(D)` computes the same RMS
  quantity from a gradient field.  `get_staple_sum(gf, dirs=None)` returns
  the local staple sum `K(x) = sum_{mu in dirs} (U_mu(x) +
  U_mu(x - mu)^dagger)`; `get_local_gauge_gradient(gf, dirs=None)` returns
  its anti-Hermitian traceless adjoint part `D(x)`.  Both default `dirs` to
  `None`, which means all four directions via `get_dirs`.
- **Coulomb slices:** `get_coulomb_functional_list(U)` and
  `get_coulomb_divergence_list(U)` return Python lists indexed by the time
  slice (component 3 of `total_site`).
- **Typed unitarity:** `get_unitarity_error_typed(gf)` is the qlat-identical
  contract: a `GaugeField` checks every site and direction, a
  `GaugeTransform` checks every site, anything else raises `TypeError`.
  `qlat_ref.mat.get_unitarity_error(gf)` remains the flexible array-level
  helper.
- **Gauge fixing:** `fix_gauge`, `fix_landau_gauge` and `fix_coulomb_gauge`
  do not modify `gf`; they return `(gt, info)` such that
  `gt * gf` (equivalently `apply_gauge_transform(gf, gt)`) is the
  gauge-fixed field.  `info` contains `gauge` (`"custom"`, `"landau"`,
  `"coulomb"`), `dirs`, `converged`, `n_iter`, `max_iter`, `eps`, `alpha`,
  `functional`, `divergence`, `functional_list` and `divergence_list`.
  `check_every` (default 10) is the cadence of checked sweeps (global
  reductions, history entries and the convergence test happen on sweeps with
  `n_iter % check_every == 0` and on the last allowed sweep); gauge updates
  are never skipped, so the fixed field is unchanged by `check_every`.
  `alpha <= 0` or `check_every < 1` raises `ValueError`.  `gt` is not
  unique (it depends on the path and residual stabilizer); compare fixed
  fields, not transformations.
- **`_fix_gauge` (exported underscore name):** defined in
  `qlat_ref.gauge_fixing` and explicitly exported in `qlat_ref.__all__`
  (and `qlat_ref.gauge.__all__`).  It is the shared internal Jacobi-iteration
  core, with keyword-only `dirs`/`gauge_name`/... arguments, and unlike the
  public drivers it returns a 3-tuple `(gt, U_fixed, info)`.  It is included
  here because it is a documented, intentionally exported interface name,
  not a private helper; its leading underscore is retained.
- **Facade/alias note:** the top-level objects `qlat_ref.fix_gauge`,
  `qlat_ref.fix_landau_gauge` and `qlat_ref.fix_coulomb_gauge` are the
  same-signature forwarding wrappers defined in `qlat_ref.gauge` (they
  forward to the canonical `qlat_ref.gauge_fixing` functions in this table);
  `_fix_gauge` is the same object in `gauge_fixing`, `gauge` and the top
  level.  `qlat_ref.gauge.get_gauge_functional`/`get_gauge_divergence` are
  separate facade wrappers with a default `dirs` and are listed in the
  facade section.  The top-level and `observables` `get_gauge_functional` /
  `get_gauge_divergence` keep `dirs` as a required positional argument.

(sec-3-5)=
### 3.5 Gauge action

The `beta`/`c1` parameter type and the reference value of the lattice gauge
action: a plaquette sum with an optional `1 x 2` rectangle improvement,
normalized as `S = (beta/3)[(1 - 8 c1) sum_P (3 - Re Tr U_P) + c1 sum_R (3 -
Re Tr U_R)]` over oriented plaquettes and rectangles.  The same value is
exposed under the qlat-named HMC entry point `gf_hamilton_node(gf, ga)`.

| Function | Signature | Module |
|---|---|---|
| `get_gauge_action` | `(gf, ga)` | `qlat_ref.gauge_action` |

- `get_gauge_action(gf, ga)` accepts a `GaugeField` or plain link array and
  a `GaugeAction`; it is the one documented module-level extra of this
  mirrored topic module (`qlat` exposes the action value through
  `gf_hamilton_node`).  `qlat_ref.hmc` and the `qlat_ref.gauge` facade
  re-export `get_gauge_action` (the HMC function `gf_hamilton_node` returns
  the same action value).
- `GaugeAction(beta, c1=0.0)` requires `beta` (no default) and defaults
  `c1=0.0`, mirroring qlat's Python constructor; `beta()` and `c1()` are
  methods, not properties.

(cls-qlat-ref-gaugeaction)=
#### GaugeAction

- **Constructor:** `GaugeAction(beta, c1=0.0)`.
- **Module:** `qlat_ref.gauge_action`
- **Base class(es):** none (standalone class).
- **Purpose:** The `beta` and `c1` parameters of a lattice gauge action.
- **Public attributes:** none public (parameters are read through `beta()` and `c1()`).
- **Operators / dunders (not method rows):** `__imatmul__` (`@=` assignment), `__eq__`/`__ne__`, `__repr__`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `beta` | `(self)` | own — return inverse coupling `beta` (method, not property) |
| `c1` | `(self)` | own — return rectangle coefficient `c1` (method, not property) |

`GaugeAction` internally stores `_beta` and `_c1` as floats;
`qlat_ref.gauge` and `qlat_ref.hmc` re-export the class/function as aliases of
the `qlat_ref.gauge_action` objects.


(sec-3-6)=
### 3.6 Gauge smearing

SU(3) projection and gauge-link smearing: full APE, spatial APE and HYP
smearing.  Every function here accepts either a `GaugeField` or a plain
`(4, L0, L1, L2, L3, NC, NC)` link array, returns a **new** `GaugeField`,
and leaves the input unmodified; accepting a plain link array is a documented
input-type extension over qlat.

| Function | Signature | Module |
|---|---|---|
| `gf_su_projection` | `(gf, tolerance=1e-08)` | `qlat_ref.smear` |
| `gf_ape_smear` | `(gf, alpha, num_step=1)` | `qlat_ref.smear` |
| `gf_ape_smear_spatial` | `(gf, alpha, num_step=1)` | `qlat_ref.smear` |
| `gf_hyp_smear` | `(gf, alpha1, alpha2, alpha3, num_step=1)` | `qlat_ref.smear` |

- `gf_su_projection(gf, tolerance=1e-08)` is qlat's trace-maximizing SU(2)-
  subgroup sweep followed by Gram-Schmidt unitarization; `tolerance` is the
  trace-gain threshold, not a matrix-element accuracy.  Non-convergence
  within the 10000-sweep cap raises `RuntimeError` (qlat's C++ implementation
  asserts).  `GaugeField.su_projection` is its in-place method form (see the
  field-types group).
- `gf_ape_smear(gf, alpha, num_step=1)` applies
  `P_SU3[(1 - alpha) U_mu(x) + (alpha/6) S_mu(x)]` with the six-staple sum;
  `num_step <= 0` returns an unchanged copy.
- `gf_ape_smear_spatial(gf, alpha, num_step=1)` updates only spatial links
  `mu = 0, 1, 2` with coefficient `alpha/4` and leaves the temporal links
  `U[3]` bit-for-bit unchanged (including no projection).
- `gf_hyp_smear(gf, alpha1, alpha2, alpha3, num_step=1)` applies the three
  nested Hasenfratz-Knechtli H3/H2/H1 levels (paper values `0.75, 0.6, 0.3`)
  with the default `1e-8` SU(3) projection tolerance; `num_step <= 0`
  returns an unchanged copy.

(sec-3-7)=
### 3.7 Wilson flow, stout smearing and energy density

Global stout smearing, one Wilson-flow step and the in-place flow driver,
and the volume-averaged / per-site gauge-field energy density.  Every
function accepts a `GaugeField` or a plain link array; the energy-density
field is returned as `qlat_ref.field.FieldRealD` with buffer
`(local_volume, 1)` `float64`.

| Function | Signature | Module |
|---|---|---|
| `gf_stout_smear` | `(gf, step_size, num_step=1)` | `qlat_ref.wilson_flow` |
| `gf_wilson_flow_step` | `(gf, epsilon, *, c1=0.0, wilson_flow_integrator_type=None)` | `qlat_ref.wilson_flow` |
| `gf_wilson_flow` | `(gf, flow_time, steps, *, c1=0.0, existing_flow_time=0.0, wilson_flow_integrator_type=None)` | `qlat_ref.wilson_flow_utils` |
| `gf_energy_density` | `(gf)` | `qlat_ref.wilson_flow` |
| `gf_energy_density_field` | `(gf)` | `qlat_ref.wilson_flow` |

- `gf_stout_smear(gf, step_size, num_step=1)` returns a new `GaugeField`;
  repeated stout steps are exactly repeated Euler Wilson-flow steps with
  `c1 = 0`; `num_step <= 0` returns an unchanged copy.
- `gf_wilson_flow_step(gf, epsilon, *, c1=0.0, wilson_flow_integrator_type=None)`
  returns a new `GaugeField` without modifying the input;
  `wilson_flow_integrator_type` accepts `None` (default, meaning
  `"runge-kutta"`), `"runge-kutta"` and `"euler"`, and raises `ValueError`
  for any other value.
- `gf_wilson_flow(gf, flow_time, steps, *, c1=0.0, existing_flow_time=0.0,
  wilson_flow_integrator_type=None)` (module
  `qlat_ref.wilson_flow_utils`) divides `flow_time` into `steps` equal
  sub-steps, evolves `gf` **in place**, and returns the `list[float]` of
  energy densities measured after each sub-step.  `existing_flow_time` only
  shifts the time label used for logging; the integrator type is validated
  at entry even when `steps == 0` (and `steps == 0` with a valid integrator
  raises `ZeroDivisionError` from `flow_time / steps`, as in qlat).
- `gf_energy_density(gf)` returns the volume average `sum_x E(x) / V`
  (source behavior; the unit field has zero energy);
  `gf_energy_density_field(gf)` returns the per-site `E(x)` on the input
  geometry as a new `FieldRealD`.  Neither modifies the input; the clover
  leaf energy definition is in the module documentation.
- Logging deviation: qlat prints one line per flow sub-step; `qlat_ref` is
  silent unless the private `qlat_ref.hmc_utils._VERBOSE` switch is set (the
  switch changes no value or RNG draw; it is not part of the public API).

(sec-3-8)=
### 3.8 Random number generation and SHA-256 helpers

The deterministic SHA-256 counter-mode `RngState` (the qlat_utils `RngState`
counterpart) and its module-only helpers: permutation and data-signature
sampling, coordinate/index conversion, and the raw SHA-256 compression/input
primitives used for test-vector parity.  Only `RngState` is exported from
`qlat_ref` at the top level; the seven functions below are defined in
`qlat_ref.rng` and are **not** in `qlat_ref.__all__`.

(cls-qlat-ref-rngstate)=
#### RngState

- **Constructor:** `RngState(x=None, y=None)`; accepted forms are `RngState()`, `RngState(seed)`, `RngState(parent)` and `RngState(parent, seed)`.  A non-`RngState` seed is rendered through `str()` unless it is `str`/`bytes`/`bytearray` (those bytes participate verbatim, with `str` UTF-8 encoded); invalid argument combinations raise `TypeError` rather than relying on `assert`.
- **Module:** `qlat_ref.rng`
- **Base class(es):** none (standalone class).
- **Purpose:** Deterministic SHA-256 counter-mode random number generator; mirrors `qlat_utils.RngState`.
- **Public attributes:** public instance attributes mirroring the C++ `RngState` members: `num_bytes`, `hash` (8 uint32 words), `type` (`ULONG_MAX` when unset), `index`, `cache` (3 uint64 words), `cache_avail`, `gaussian`, `gaussian_avail`.  They are exposed for tests and the momentum code; a user normally calls the generation methods.
- **Operators / dunders (not method rows):** `__imatmul__` (`@=` assignment), `__copy__`/`__deepcopy__`, pickling (`__getstate__`/`__setstate__`/`__reduce__`), `__repr__`.

| Method | Signature | Origin/Notes |
|---|---|---|
| `c_rand_gen` | `(self, size)` | own — random coordinate in `size` as a 4-tuple |
| `copy` | `(self, is_copying_data=True)` | own — copy; `is_copying_data=False` returns an unseeded default state (qlat quirk) |
| `g_rand_arr` | `(self, shape)` | own — `(shape,)` `float64` standard-normal array |
| `g_rand_gen` | `(self, center=0.0, sigma=1.0)` | own — Gaussian float (polar Box-Muller with cached second value) |
| `get_state` | `(self)` | own — 104-byte state blob (format version 1, byte-compatible with qlat) |
| `newtype` | `(self, type_)` | own — documented extension: copy with stream type tag; raises `ValueError` on invalid/tagged state |
| `rand_arr` | `(self, shape)` | own — `(shape,)` `uint64` array |
| `rand_gen` | `(self)` | own — uniform `int` in `[0, 2**64 - 1]` |
| `reset` | `(self)` | own — reset to the default SHA-256 IV state |
| `select` | `(self, seq)` | own — uniform element of sized/indexable `seq`; `TypeError` if non-sized, `ValueError` if empty |
| `set_state` | `(self, state)` | own — validate then restore from a state blob (no partial mutation) |
| `split` | `(self, seed)` | own — child state for a `str`/`bytes` label; parent unchanged |
| `split_inplace` | `(self, sindex)` | own — fork the state in place using a `str`/`bytes` label |
| `u_rand_arr` | `(self, shape)` | own — `(shape,)` `float64` uniform `[0, 1)` array |
| `u_rand_gen` | `(self, lower=0.0, upper=1.0)` | own — uniform float in `[lower, upper)` |

- **Exactness:** the integer surface (`rand_gen`, `c_rand_gen`, `select`,
  `random_permute`, `rand_arr`) is bit-exact against the C++ implementation;
  the floating-point surface (`u_rand_gen`, `g_rand_gen`, `u_rand_arr`,
  `g_rand_arr`) follows the same draws and is bit-identical on x86-64 glibc.
  Arrays are filled in C (row-major) order as a ravel view.
- **Splitting/tagging:** `split(seed)` accepts a `str`/`bytes` label (the
  implementation also accepts `bytearray`; anything else raises `TypeError` as
  in qlat's binding); the constructor
  additionally accepts an `int` seed (`RngState(42)` produces the same state
  as `RngState("42")`), and `RngState(parent, seed)` produces the same state
  as `parent.split(seed)` for a str/bytes label.
  `newtype(type_)`, `reset()` and `split_inplace` are documented extensions
  not exposed by qlat's Python binding (all three are in `TYPE_EXTRAS`; see
  coverage).  `split_inplace` formats the label as
  `"[<index>] {<sindex>}"` (or `"[<type>,<index>] {<sindex>}"`) padded with
  ASCII spaces to a multiple of 64 bytes and uses raw SHA-256 compression
  without final padding, so it depends on the accumulated chain depth.
- **State blob:** `get_state()` returns 104 bytes (`b"QLATRNG"`, version
  `0x01`, 24 little-endian `uint32` words), byte-identical to C++ qlat's
  `exportRngState`; `set_state()` validates the whole blob before assigning
  anything (no partial mutation), and pickling uses the same blob.
  `copy(is_copying_data=False)` returns an unseeded default state (matching
  the qlat binding quirk).  No MPI broadcast is performed (single process).

| Function | Signature | Module |
|---|---|---|
| `random_permute` † | `(l, rs)` | `qlat_ref.rng` |
| `get_data_sig` † | `(x, rs)` | `qlat_ref.rng` |
| `coordinate_from_index` † | `(index, size)` | `qlat_ref.rng` |
| `index_from_coordinate` † | `(x, size)` | `qlat_ref.rng` |
| `process_block` † | `(old_hash, data)` | `qlat_ref.rng` |
| `process_input` † | `(old_hash, num_bytes, data)` | `qlat_ref.rng` |
| `get_hash` † | `(data)` | `qlat_ref.rng` |

- `random_permute(l, rs)` returns a new list with the deterministic
  Fisher-Yates permutation of `l`; it copies `rs`, so the caller's
  `RngState` is not advanced.
- `get_data_sig(x, rs)` returns a real/complex signature of `x` viewed as a
  1-D array: an `ndarray` is multiplied by a uniform random array in `[-1, 1]`
  and summed using a copy of `rs`; `int`/`float` and `complex` return
  themselves, an object with `get_data_sig` delegates, and anything else
  returns `None`.
- `coordinate_from_index(index, size)` returns a 4-component list with
  component 0 varying fastest; `index_from_coordinate(x, size)` is its
  inverse.  (These are distinct from the private `_coordinate_from_index`/
  `_index_from_coordinate` helpers in `qlat_ref.base`; the gauge facade
  lists the latter in its `__all__`, see exclusions.)
- `process_block(old_hash, data)` is one raw SHA-256 compression of exactly
  64 bytes: an 8-word chaining value in, a new 8-word list out.
  `process_input(old_hash, num_bytes, data)` hashes a message continuing a
  prefix hash (with standard SHA-256 padding); `get_hash(data)` returns the
  SHA-256 digest of `data` as a list of 8 uint32 words.


(sec-3-9)=
### 3.9 Pure-gauge HMC

Building blocks and trajectory drivers for pure-gauge Hamiltonian Monte
Carlo: momentum initialisation, the kinetic and gauge Hamiltonians, the
molecular-dynamics force and its dual, link evolution, the Omelyan
force-gradient integrator and the Metropolis trajectory driver.  The module
split mirrors qlat (`qlat_ref.hmc` for the building blocks,
`qlat_ref.hmc_utils` for the drivers); everything is single-process, so
`*_node` quantities are global.

| Function | Signature | Module |
|---|---|---|
| `set_rand_gauge_momentum` | `(gm, sigma, rng)` | `qlat_ref.hmc` |
| `gm_hamilton_node` | `(gm)` | `qlat_ref.hmc` |
| `gf_hamilton_node` | `(gf, ga)` | `qlat_ref.hmc` |
| `set_gm_force` | `(gm_force, gf, ga)` | `qlat_ref.hmc` |
| `set_gm_force_dual` | `(gm_force_dual, gf, gm_force)` | `qlat_ref.hmc` |
| `gf_evolve` | `(gf, gm, step_size)` | `qlat_ref.hmc` |
| `gf_evolve_dual` | `(gf, gm_dual, step_size)` | `qlat_ref.hmc` |
| `metropolis_accept` | `(delta_h, traj, rs)` | `qlat_ref.hmc_utils` |
| `gm_evolve_fg_pure_gauge` | `(gm, gf_init, ga, fg_dt, dt)` | `qlat_ref.hmc_utils` |
| `run_hmc_evolve_pure_gauge` | `(gm, gf, ga, n_step, md_time=1.0)` | `qlat_ref.hmc_utils` |
| `run_hmc_pure_gauge` | `(gf, ga, traj, rs, *, is_reverse_test=False, n_step=6, md_time=1.0, is_always_accept=False)` | `qlat_ref.hmc_utils` |

- **Mutations and returns:** `set_rand_gauge_momentum`, `set_gm_force`,
  `set_gm_force_dual`, `gf_evolve`, `gf_evolve_dual` and
  `gm_evolve_fg_pure_gauge` act in place and return `None` (the force
  setters initialise their output geometry themselves; `gm_evolve_fg` never
  mutates `gf_init`).  `gm_hamilton_node` and `gf_hamilton_node` return
  `float`; `metropolis_accept` returns `(flag, accept_prob)`;
  `run_hmc_evolve_pure_gauge` mutates **both** `gm` and `gf` and returns
  `delta_h`; `run_hmc_pure_gauge` mutates `gf` in place on accept and returns
  `(flag, delta_h)`.
- **Momentum:** `set_rand_gauge_momentum(gm, sigma, rng)` uses qlat's
  `(gm, sigma, rng)` order (different from the method form
  `GaugeMomentum.set_rand(rng, sigma=1.0)`), delegating to that method; the
  draw uses `rng.split(str(gindex))` per site and fills Gaussian
  anti-Hermitian traceless matrices distributed as
  `exp[-Tr(M^2)/(2 sigma^2)]`.
- **Hamiltonians:** `gm_hamilton_node(gm)` is
  `K = sum_{x,mu} (-1/2) Tr(P_mu(x)^2)`; `gf_hamilton_node(gf, ga)` is the
  plaquette-plus-rectangle gauge action of `get_gauge_action` (the free-field
  unit configuration has `S = 0` exactly).  `gf_hamilton_node(gf, ga)`
  returns the same value as `qlat_ref.gauge_action.get_gauge_action(gf, ga)`.
- **Force and evolution:** `set_gm_force(gm_force, gf, ga)` fills
  `F_mu(x) = trless_antiherm(-beta/3 * U_mu(x) S_mu(x)^dagger)` where `S_mu`
  is the `c1`-weighted staple sum; `set_gm_force_dual(gm_force_dual, gf,
  gm_force)` fills `F^dual_mu(x) = -U_mu(x)^dagger F_mu(x) U_mu(x)`.
  `gf_evolve(gf, gm, step_size)` updates links in place by
  `exp(step_size * P_mu(x)) U_mu(x)` and `gf_evolve_dual(gf, gm_dual,
  step_size)` by `U_mu(x) exp(-step_size * P^dual_mu(x))`, both using the
  order-20 truncated exponential and Gram-Schmidt re-unitarization.  The
  same-site momentum action `gm_apply_gauge_transformation` is defined in
  `qlat_ref.field` and re-exported unchanged by `qlat_ref.hmc` (documented in
  the field-types group).
- **Integrator and driver:** `gm_evolve_fg_pure_gauge(gm, gf_init, ga, fg_dt,
  dt)` is the force-gradient momentum half-kick; `run_hmc_evolve_pure_gauge(gm,
  gf, ga, n_step, md_time=1.0)` runs the Omelyan/minimum-norm force-gradient
  scheme with `dt = md_time / n_step` and returns `H(final) - H(initial)`
  (`md_time` may be negative for reversibility).  `run_hmc_pure_gauge`
  splits `rs` by `str(traj)` and into the `"set_rand_gauge_momentum"` and
  `"metropolis_accept"` streams, runs the trajectory on an internal copy,
  applies the Metropolis test (`delta_h <= 0` unconditionally accepted, else
  `accept_prob = exp(-delta_h)` and the uniform draw `rs.u_rand_gen(0.0, 1.0)
  <= accept_prob`), and copies the trial field back into `gf` on accept (or
  always when `is_always_accept=True`); `traj` is used only for the progress
  line.  `is_reverse_test` is supported here as qlat's in-driver reversed
  trajectory gate.  `metropolis_accept` returns the flag directly with no
  MPI broadcast.
- **Logging:** qlat prints one progress line per trajectory; `qlat_ref` is
  silent unless the private `qlat_ref.hmc_utils._VERBOSE` switch is set (a
  logging switch only; it changes no value or RNG draw and is not part of the
  public API).

(sec-3-10)=
### 3.10 Canonical gauge-fixed HMC (CGFHMC)

Canonical pure-gauge HMC (`qlat_ref.cgfhmc`): a Landau gauge-fixing
projection of both links and momentum after every molecular-dynamics step
plus a Fourier-mode-dependent partial momentum refresh, with per-mode `c(k)`
fields, a compact step-dependent `c` schedule and the trajectory driver.
`GaugeField` is updated in place on accept; the `info_out` dict receives the
gauge-fixing and refresh statistics, while the Metropolis accept variable is
the internal `delta_h - dK_sum`.

| Function | Signature | Module |
|---|---|---|
| `k_vectors` | `(geo)` | `qlat_ref.cgfhmc` |
| `k_squared` | `(geo)` | `qlat_ref.cgfhmc` |
| `resolve_k_cut` | `(geo, units)` | `qlat_ref.cgfhmc` |
| `regularize_c_field` | `(c, *, in_place=False, allow_nan='raise')` | `qlat_ref.cgfhmc` |
| `generate_c_field` | `(geo, func)` | `qlat_ref.cgfhmc` |
| `c_field_from_file` | `(path)` | `qlat_ref.cgfhmc` |
| `get_shell_mask` | `(geo, n_shells=14, d_shell=None)` | `qlat_ref.cgfhmc` |
| `schedule_from_periods` | `(periods, n_shells=None)` | `qlat_ref.cgfhmc` |
| `schedule_from_steps` | `(steps, n_shells=None)` | `qlat_ref.cgfhmc` |
| `schedule_from_tk` | `(*, n_shells=None, rounding='nearest', n_step=None)` | `qlat_ref.cgfhmc` |
| `validate_schedule` | `(schedule, n_shells=None)` | `qlat_ref.cgfhmc` |
| `schedule_sha256` | `(schedule)` | `qlat_ref.cgfhmc` |
| `schedule_n_step_hint` | `(schedule)` | `qlat_ref.cgfhmc` |
| `schedule_fire_steps` | `(schedule, n_step)` | `qlat_ref.cgfhmc` |
| `schedule_step_weights` | `(schedule, step, n_shells=None)` | `qlat_ref.cgfhmc` |
| `c_field_from_schedule` | `(schedule, geo, step, n_shells=None)` | `qlat_ref.cgfhmc` |
| `get_schedule_summary` | `(schedule, geo=None, *, n_step=None, tk_source=None)` | `qlat_ref.cgfhmc` |
| `partial_refresh_momentum_mode` | `(gm, rng, c_field)` | `qlat_ref.cgfhmc` |
| `run_hmc_cgfhmc_pure_gauge` | `(gf, ga, traj, rs, *, c_field=None, c_schedule=None, is_reverse_test=False, n_step=6, md_time=1.0, is_always_accept=False, gauge_fix_max_iter=25, gauge_fix_eps=1e-10, gauge_fix_alpha=0.1, gauge_fix_check_every=25, info_out=None)` | `qlat_ref.cgfhmc` |

- **Mode grid and `c(k)` fields:** `k_vectors(geo)` returns the folded
  momenta on the grid shaped `(Lx, Ly, Lz, Lt)` (qlat's `total_site` axis
  order, covering `[-pi, pi)` with the Nyquist index included; this is not
  the `(Nt, Nx, Ny, Nz)` site order of the field buffer).
  `k_squared(geo)` is `sum_i k_i^2`; `resolve_k_cut(geo, units)` returns a
  threshold in units of `2*pi/Lx` (`units` is qlat's parameter name).
  `regularize_c_field(c, *, in_place=False, allow_nan='raise')` clips into
  `[0, 1]` and averages with the central-inversion partner to enforce
  evenness; `allow_nan="zero"` maps non-finite entries to `0.0` (a frozen
  mode) and counts them, while `"raise"` refuses them.  `generate_c_field(geo,
  func)` calls `func(k_vec)` once and always regularizes the result;
  `c_field_from_file(path)` loads a 4-D `.npy` field and regularizes it.
  Both `regularize_c_field` and `generate_c_field` expose the diagnostics of
  the last call as the function attribute `.last_report` (keys
  `n_nonfinite_zeroed`, `n_clipped_low`, `n_clipped_high`,
  `max_asymmetry_removed`, `c_min`, `c_max`, `c_mean`, `is_even`; the
  generate report also records `total_site`).  `get_shell_mask(geo,
  n_shells=14, d_shell=None)` labels each mode by `|k|` shell using
  `min(floor(|k|/D + 1e-9), n_shells - 1)` with `D = 2*pi/Lx` (or
  `d_shell`), labels the zero mode `-1`, and returns an `int64` even mask;
  `n_shells` defaults to `N_SHELLS_DEFAULT = 14`.
- **Compact schedules:** `schedule_from_periods(periods, n_shells=None)` and
  `schedule_from_steps(steps, n_shells=None)` build compact spec dicts
  (`{"kind": "periods"|"steps", "n_shells": ..., "periods": ...|"steps": ...}`)
  rather than `n_step`-length matrices; `schedule_from_tk(*, n_shells=None,
  rounding='nearest', n_step=None)` builds the campaign schedule from
  `TK_MD_DEFAULT` (`rounding='nearest'` gives `TK_PERIODS_DEFAULT`;
  `rounding='banked'` builds a step-list spec and requires `n_step`);
  shells in `SHELLS_FROZEN = (0, 1)` are never refreshed.  `validate_schedule`
  validates and returns a canonical copy (never repairs; unknown kind,
  malformed field or wrong shell count raises `ValueError`);
  `schedule_sha256(schedule)` hashes the canonical specification;
  `schedule_n_step_hint(schedule)` returns the longest firing step;
  `schedule_fire_steps(schedule, n_step)` computes per-shell firing steps
  (`1 <= t < n_step`); `schedule_step_weights(schedule, step, n_shells=None)`
  returns per-shell 0/1 weights for one step; `c_field_from_schedule(schedule,
  geo, step, n_shells=None)` expands that step's weights through the shell
  mask into a per-mode `c(k)` field (uniform steps fill every mode including
  `k = 0`; a non-uniform step sets the weight of `k = 0` to `0.0`);
  `get_schedule_summary(schedule, geo=None, *, n_step=None, tk_source=None)`
  returns the JSON-serializable provenance/cost-model dict derived from the
  spec.
- **Partial refresh:** `partial_refresh_momentum_mode(gm, rng, c_field)`
  applies `P_k <- sqrt(1 - c(k)^2) P_k + c(k) xi_k` per Fourier mode and
  returns `(applied, dK, info)` where `dK` is `K(after) - K(before)` with
  `K = gm_hamilton_node`.  A constant `c` takes the real-space fast path;
  other profiles use the unitary FFT (`norm="ortho"`).  With `c` identically
  zero it is a strict no-op: **no RNG draw** is taken, `gm` stays
  bit-identical, and `applied`/`info["no_op"]` report it.  The input `c_field`
  must already satisfy `0 <= c <= 1` and evenness (`ValueError` otherwise;
  regularize first); `info` records `c_min`, `c_max`, `c_mean`, `n_modes`,
  `n_modes_refreshed`, `n_modes_frozen`, `is_uniform`, `is_even`,
  `max_asymmetry`, `n_site`, `no_op` and `path`.
- **Driver:** `run_hmc_cgfhmc_pure_gauge(gf, ga, traj, rs, *, c_field=None,
  c_schedule=None, ...)` shares the first four positional and next four
  keyword-only parameters of `run_hmc_pure_gauge` (same defaults, so the two
  are interchangeable) and adds the CGFHMC keyword-only parameters.  Exactly
  one of `c_field`/`c_schedule` must be given (`ValueError` otherwise; a
  schedule whose longest firing step is `>= n_step` is refused, i.e.
  `schedule_n_step_hint(schedule) >= n_step`).  Per MD step it
  applies Landau gauge fixing to links and momentum at the same phase point
  and the mode-dependent partial refresh; the Metropolis test uses
  `delta_h_accept = delta_h - dK_sum` while the returned `delta_h` is the raw
  trajectory energy violation.  On accept `gf` is updated in place (take
  `gf.copy()` beforehand if needed); `is_always_accept` forces the update.
  `is_reverse_test=True` raises `NotImplementedError` (a CGFHMC trajectory is
  not time reversible because gauge fixing discards phase-space information).
  `gauge_fix_max_iter=25`, `gauge_fix_eps=1e-10`, `gauge_fix_alpha=0.1`,
  `gauge_fix_check_every=25` configure the per-step fixing;
  `info_out` (a dict) is filled in place with `dK_sum`, `n_refresh_applied`,
  `n_step`, `n_fix`, `fix_n_iter_total`, `fix_n_iter_max`, `fix_n_converged`,
  `fix_divergence_max`, `delta_h_raw` and `delta_h_accept` plus the refresh
  provenance (`steps_applied`, `n_modes_refreshed_per_step`, and when a
  schedule is used `c_schedule_present`, `c_schedule_kind`,
  `c_schedule_n_shells`, `c_schedule_sha256`, `c_schedule_shell_definition`,
  `c_schedule_periods`).  RNG tree: `rs.split(str(traj))` then
  `"set_rand_gauge_momentum"`, `"partial_refresh_momentum_base"` (split per
  step as `f"partial_refresh_momentum.{i}"`) and `"metropolis_accept"`.
  Single process: the refresh requires the whole lattice on one node (qlat
  uses a distributed FFT).  Exactness caveat: the composite algorithm is
  exact HMC only for a uniform `c`; mode-dependent schedules are supported
  empirically, not proven, and `t_k` is a tuning input only.


(sec-3-11)=
### 3.11 Historical gauge facade (`qlat_ref.gauge`)

The stable gauge-only facade keeps the historical one-argument/plain-array
call style working.  It aggregates the gauge-facing types, observables,
gauge-fixing and gauge-action names, the array helpers, `RngState`, and two
defaulted accessor wrappers; it does **not** re-export the HMC, smearing or
Wilson-flow functions (use the top level or the topic module for those).
`qlat_ref.gauge.__all__` has 44 entries: 5 facade-local wrappers plus 39
re-exported entries.

The only facade-local callables with a **different** interface from the
top-level bindings are the two compatibility accessors (the facade gives
`dirs` a default of all four directions; the top level and `observables`
keep qlat's required positional `dirs`):

| Function | Signature | Module |
|---|---|---|
| `get_gauge_functional` | `(gf, dirs=(0, 1, 2, 3))` | `qlat_ref.gauge` |
| `get_gauge_divergence` | `(gf, dirs=(0, 1, 2, 3))` | `qlat_ref.gauge` |

The other three facade-local wrappers are `fix_gauge`, `fix_landau_gauge`
and `fix_coulomb_gauge`; they have the **same signatures** as the canonical
`qlat_ref.gauge_fixing` drivers (documented in the gauge-functionals group)
and are the objects bound at top level as `qlat_ref.fix_*`.  They forward to
the `gauge_fixing` drivers.  No separate function rows are given for these
three wrappers: the `fix_*` rows in §3.4 carry the records (labeled
`qlat_ref.gauge_fixing`) and their signatures are identical, so those rows
serve both the canonical drivers and the top-level wrappers.  `_fix_gauge`
is a re-export of the same `gauge_fixing._fix_gauge` object (the explicitly
exported underscore name).

Re-exports (all same objects as the canonical definitions above; listed once
in this inventory):

| Canonical module | Re-exported names in `qlat_ref.gauge.__all__` |
|---|---|
| `qlat_ref.base` | `NC`, `Coordinate`, `Geometry`, `get_dirs`, `get_total_site`, `_coordinate_from_index`\*, `_index_from_coordinate`\* |
| `qlat_ref.mat` | `ColorMatrix`, `get_matrix_adjoint`, `get_traceless_antihermitian_part`, `get_su3_exp`, `get_unitarized`, `get_unitarity_error`, `check_unitarity`, `get_random_su3_field` |
| `qlat_ref.field` | `FieldColorMatrix`, `GaugeField`, `GaugeMomentum`, `GaugeTransform`, `apply_gauge_transform`, `apply_gauge_transform_to_momentum`, `get_array_from_field`, `get_field_from_array`, `get_local_gauge_gradient`, `get_random_gauge_field`, `get_random_gauge_transform`, `get_staple_sum`, `get_unit_gauge_field`, `gm_apply_gauge_transformation` |
| `qlat_ref.observables` | `get_coulomb_divergence_list`, `get_coulomb_functional_list`, `get_divergence_from_gradient`, `get_link_array`, `get_site_array`, `get_unitarity_error_typed` |
| `qlat_ref.gauge_fixing` | `_fix_gauge` |
| `qlat_ref.gauge_action` | `GaugeAction`, `get_gauge_action` |
| `qlat_ref.rng` | `RngState` |

\* `_coordinate_from_index` and `_index_from_coordinate` are private
`qlat_ref.base` helpers that appear in `qlat_ref.gauge.__all__` for
historical completeness; they are **not** in `qlat_ref.__all__` and are
excluded from the callable inventory (see exclusions).  `qlat_ref.gauge`
does not re-export `FieldRealD`, any HMC/smearing/Wilson-flow name, or the
`cgfhmc`/`rng` modules; its `get_gauge_functional`/`get_gauge_divergence`
are its own defaulted wrappers, not re-exports of the `observables` versions.


(sec-3-12)=
### 3.12 Public module-level constants and defaults

All non-underscore module-level data names in the 14 modules (12 unique
names): `NC` is the one constant exported at top level; the other eleven are
module-only public names in `qlat_ref.rng` (4) and `qlat_ref.cgfhmc` (7).
`NC` is defined in `qlat_ref.base` and imported by other modules for internal
use; only its canonical definition is listed.

| Constant | Value / content | Module | Exposure / notes |
|---|---|---|---|
| `NC` | `3` | `qlat_ref.base` | top-level export (`qlat_ref.__all__`); number of colours |
| `ULONG_MAX` | `0xFFFFFFFFFFFFFFFF` | `qlat_ref.rng` | module-only; `RngState.type` sentinel for an untagged stream (max uint64) |
| `MASK32` | `0xFFFFFFFF` | `qlat_ref.rng` | module-only; 32-bit mask for SHA-256 arithmetic |
| `TWO_POW_M64` | `2**-64` (computed as `1/(2**32)/(2**32)`) | `qlat_ref.rng` | module-only; factor converting a raw 64-bit draw to a uniform float |
| `SHA256_IV` | `(0x6A09E667, 0xBB67AE85, 0x3C6EF372, 0xA54FF53A, 0x510E527F, 0x9B05688C, 0x1F83D9AB, 0x5BE0CD19)` | `qlat_ref.rng` | module-only; standard SHA-256 initial chaining value (8 big-endian uint32 words) |
| `N_SHELLS_DEFAULT` | `14` | `qlat_ref.cgfhmc` | module-only; default number of `abs(k)` shells (campaign partition: shells 0-12 plus merged tail 13) |
| `SHELL_DEFINITION` | `'floor(abs(k)/D); D=2*pi/Lx; clamp=n_shells-1; k=0 in no shell (weight 0, never refreshed; still dynamical)'` | `qlat_ref.cgfhmc` | module-only; literal shell-partition description recorded in provenance |
| `SHELLS_FROZEN` | `(0, 1)` | `qlat_ref.cgfhmc` | module-only; shells that are never refreshed (deliberate freeze; period `0`) |
| `TK_DT` | `0.125` | `qlat_ref.cgfhmc` | module-only; MD-time lag-grid spacing of the measured `t_k` table |
| `TK_MD_DEFAULT` | `(math.inf, math.inf, 1.0669070533559113, 0.7163907022785191, 0.6318480245841991, 0.5762154071567409, 0.5292262265444082, 0.49045600024275904, 0.4621449254779272, 0.4343021920530961, 0.41095599879381145, 0.3889912317326074, 0.3698529323047929, 0.35260691655847615)` | `qlat_ref.cgfhmc` | module-only; per-shell `t_k` in MD time (first two are `math.inf`: shells 0 and 1 have no resolved crossing) |
| `TK_PERIODS_DEFAULT` | `(0, 0, 9, 6, 5, 5, 4, 4, 4, 3, 3, 3, 3, 3)` | `qlat_ref.cgfhmc` | module-only; approved campaign comb from `TK_MD_DEFAULT` rounded once per shell, with frozen shells 0 and 1 set to period `0` |
| `TK_SOURCE` | `'tmp/hmc-test/results/t8-t3/refresh-intervals-from-force-zero/periods.json + table.md + notes.md; c=0 ensemble, 11 trajectories; force; first +->- zero crossing; t=0 global-ratio estimator; linear interpolant on the dt=0.125 grid; nearest MD step; data: results/t8-t3/ensemble/curves_avg_t0.json /arms/c=0/curves/force'` | `qlat_ref.cgfhmc` | module-only; verbatim provenance string of the `t_k` measurement |

(scope-notes)=
## 4. Scope notes and exclusions

This inventory covers the installed public Python surface of `qlat_utils`, `qlat`, and `qlat_ref`. The following boundaries are intentional and are not expanded by implication.

**Included.** All public module-level functions and classes of the installed `qlat_utils` (23), `qlat` (53), and `qlat_ref` (14) submodules, including module-only names (`†` or `qlat.<module>.<name>`), the legacy module-only `qlat.vector_utils` group, `qlat.field_double` helpers, and the `qlat_utils` module-only `q_fit_corr`, `q_fit_corr_2`, `q_hlt_reconstruction`, and `qplot` helpers. Public constructors, public methods (own and inherited), and the curated non-callable public data/configuration names in §1.18, §2.18, and §3.12 are included.

**Excluded:**

- **Private names and internal helpers:** all other leading-underscore module-level definitions, except `qlat_ref._fix_gauge`, which is explicitly in `qlat_ref.__all__` (and `qlat_ref.gauge.__all__`) and documented as an intentional public export. Private helpers named in class notes (for example `ColorMatrix._from_array`, `qlat_ref.base._coordinate_from_index`/`_index_from_coordinate` which appear in `qlat_ref.gauge.__all__` for historical completeness but not in `qlat_ref.__all__`) are excluded.
- **Operators, dunders, properties, and private methods:** method tables contain only public non-constructor methods. Operators/dunders (`__getitem__`, `__mul__`, `__imatmul__`/`@=`, `__array__`, `__enter__`/`__exit__`, buffer protocol, pickling, etc.) and properties are not method rows. A few user-facing operator notes are retained in `qlat_ref` class blocks as documentation, and `qlat` inverter class purposes note that inversion is invoked with `inverter * prop_src`; none of these adds a method row. Public attributes/properties mentioned in class blocks (for example `LatData.view_count`, `Cache.cache_keys`, the read-only `qlat_ref` field properties, and `RngState`'s public state attributes) are documented as attributes, not methods.
- **Internal `class q` namespace helpers:** module-local `class q:` blocks used for module-local imports throughout the source tree are excluded, together with the top-level `q` class from `qlat_utils.parallel`. The `qlat.q` collision is recorded in Section 2's package notes.
- **Third-party/stdlib leakage:** imported non-Qlattice callables and modules that leak through star imports (`np`, `OrderedDict`, `pformat`, stdlib `json`, `multiprocessing` objects, etc.) are excluded.
- **CLI, template, and test helpers:** package `__main__` entry points and `scripts/` CLI implementations; the source-only code-generation helper `tempita.py` (not installed in this environment for `qlat_utils` or `qlat`); and the historical `qlat_ref.tests` / `tests.py` test shim (not a public module entry; the 14 public `qlat_ref` modules are those in `__all__`). CLI helper behaviour and options are not part of the Python API inventory.
- **Separate modules/packages:** the top-level `qlat_gpt` module installed by `qlat` is a separate GPT interface and is not expanded here; `qlat.auto_contractor` is not installed in the `result-py-local` environment and is not covered; the separate `qlat_grid` and `qlat_cps` packages are outside the three-package scope.
- **Module-local mutable state and non-exported data:** module-level mutable state not listed in the curated data tables (for example `q_fit_corr.mp_pool_global`/`n_proc_global`, `qplot.valid_fn_chars`, and the `qlat_utils.c` loader state `ext`/`ext2`/`flags`/`lib_path`) is outside the function/class inventory. `qlat` module-local constants other than the top-level `qlat`-owned names in §2.18 and the `qlat.field_type_dict.__all__` data are not exhaustively enumerated. `qlat_ref` private switches such as `hmc_utils._VERBOSE` are logging-only and excluded.
- **`qlat_utils` APIs in `qlat`:** all 378 public `qlat_utils` callables and shared data are re-exported identically by `qlat`; they are documented once in Section 1 and are not repeated in Section 2. The three collisions (`q`, `c`, `utils_io`) are recorded in Section 2's package notes. `qlat_ref` has no dependency on `qlat`; names shared with `qlat` are a parity surface, not re-exports.

(appendix-a)=
## Appendix A. Coverage summary

This appendix reproduces the coverage statements and counts supplied by the three package sections, then reconciles row counts and alias accounting across packages. All counts are row counts or labeled object counts; no new totals are invented.

(app-a-1)=
### A.1 qlat_utils


**Verified counts (current-tree `qlat_utils` 1.22, Python 3.14.10; API after the DataType/DataView refresh):**

| Metric | Count | Basis |
|---|---|---|
| Top-level public functions | 333 | callable objects at `qlat_utils.<name>` whose `__module__` starts with `qlat_utils.` |
| Top-level public classes | 45 | `qlat_utils` top-level classes |
| Top-level public callables | 378 | 333 functions + 45 classes |
| Module-only public functions | 61 | module-owned objects not exported at package top level (58 distinct names) |
| Module-only public classes | 3 | `Buffer`, `HmcParams`, `MpPoolSingle` |
| Total public functions (objects) | 394 | all module-owned functions; 388 distinct names |
| Total public classes | 48 | 45 top-level + 3 module-only |
| Classes with public methods | 38 | of 48 classes; 10 classes have no public methods (constructor only) |
| Public class–method pairs | 274 | 253 defined on the class + 21 inherited (`dict`/JSON bases) |
| Method rows in this section | 187 | the 18 concrete `ElemType` subclasses share a 5-row table (saving 85 pair rows); the single `LatData` class uses the 33-row table; `DataType` has a 4-row table |
| Function name collisions across modules | 6 | see list below |
| Top-level non-callable public data names | 25 | listed above, not counted in callable totals |
| Modules examined | 23 | all public `qlat_utils` submodules except CLI/codegen/test helpers |

**Module-only public functions by module (61 objects):** `qlat_utils.q_fit_corr` 19, `qlat_utils.q_fit_corr_2` 7, `qlat_utils.q_hlt_reconstruction` 20, `qlat_utils.qplot` 14, `qlat_utils.cutils` 1 (`q_fit_corr` includes 2 classes; `q_hlt_reconstruction` has 13 names in `__all__` but 20 public definitions, all listed; `qplot` has 14 module-only public helpers alongside its 8 top-level functions; `Buffer` is the `types` module-only class; `HmcParams`/`MpPoolSingle` are `q_fit_corr` module-only classes).

**Verification checks performed:**

- All 394 module-owned function objects and 48 public classes are assigned to exactly one group/class block; counts sum to the extracted totals (333 top-level functions + 61 module-only functions; 45 top-level classes + 3 module-only classes).
- All 187 names in `qlat_utils.c.__all__` (153 functions + 32 classes + 2 data: `DEFAULT_DTYPE`, `SUPPORTED_DTYPES`) exist at top level and are identical objects to the per-module definitions already listed; they add no duplicate rows.
- All 18 concrete `ElemType` subclasses expose the same five `py_*` staticmethods (all defined on each subclass); `LatData` has 33 public methods, `DataType` has the four public methods `from_str`, `from_numpy`, `to_str` and `to_numpy`, and the removed `LatData` shim classes are absent (verified programmatically).
- Top-level callable aliasing check: no two of the 378 top-level callable names share the same object; `qlat_utils.qplot.__all__` lists 11 exported names (8 functions + 3 data); `qlat_utils.q_hlt_reconstruction.__all__` lists 13 functions; no `__all__` contains underscore-prefixed names, so no exported underscore names were added.
- Every table row was generated from the runtime objects; Cython constructors were taken from `.pyx` source (or the remaining `.pyx.in` template where used) and `QFile`/`QarFile` keyword-only behavior was confirmed by runtime calls (positional args raise `TypeError`).

**Name collisions (same function name, different objects):**

- `clear_all_caches`: top-level `qlat_utils.cache.clear_all_caches` (cleans Python cache tree, then C++ cache) vs module-only `qlat_utils.cutils.clear_all_caches` (C++ clear only).
- `qremove_all`: top-level `qlat_utils.cutils.qremove_all` (filesystem removal) vs module-only `qlat_utils.qplot.qremove_all` (plot-folder cleanup).
- `mk_file_dirs`: top-level `qlat_utils.utils_io.mk_file_dirs` vs module-only `qlat_utils.qplot.mk_file_dirs`.
- `build_corr_from_param_arr`, `mk_data_set`, `mk_fcn`: defined independently (different signatures/implementations) in both `qlat_utils.q_fit_corr` and `qlat_utils.q_fit_corr_2`; all three pairs are module-only and appear twice in the fitting table with the Module column distinguishing them.

**Aliases, shadowing, and exclusions:**

- **Aliases/re-exports:** no same-object aliases among top-level callables/classes. `qlat_utils.__init__` has no `__all__` and star-imports `c`, `timer`, `ama`, `load_prop`, `cache`, `utils`, `utils_io`, `data`, `jackknife_utils`, `qplot`, `parallel`, `json`, `lru_cache`; `qlat_utils.c.__all__` is a re-export manifest, not additional API. `qlat_utils.q_fit_corr` and `qlat_utils.q_fit_corr_2` are bound as module attributes at package top; `qlat_utils.q_hlt_reconstruction` is not imported by `__init__` and must be imported explicitly.
- **Module-attribute shadowing:** `qlat_utils.cache` is the `Cache` instance `cache` (not the module), `qlat_utils.timer` is the `timer` function, `qlat_utils.load_prop` is the `load_prop` function, and `qlat_utils.json` resolves to the stdlib `json` module (leaked by the star import in `qlat_utils/json.py`). Import the modules explicitly (`importlib.import_module("qlat_utils.json")`, etc.) or use the Module column paths shown. `qlat_utils.types` resolves to the extension module `qlat_utils.types`.
- **Excluded internal/third-party names:** module-local `class q` import namespaces (present in `ama`, `cache`, `data`, `jackknife_utils`, `load_prop`, `parallel`, `q_fit_corr`, `q_fit_corr_2`, `q_hlt_reconstruction`, `qar`, `qplot`, `rng_state`, `utils`, `utils_io`) and the top-level `q` class (from `parallel`) are excluded. Imported third-party/std-lib callables and modules (`np`, `OrderedDict`, `pformat`, stdlib `json`, `multiprocessing` objects, etc.) are excluded. Private/dunder methods and operators are excluded.
- **Out of scope / not tabled:** CLI implementation (`qlat_utils.__main__`, `scripts/`), source-only code-generation helper `tempita.py` (not installed), and the non-callable data/state objects listed above. Module-level mutable state such as `q_fit_corr.mp_pool_global`/`n_proc_global`, `qplot.valid_fn_chars`, and `c`/loader state (`ext`, `ext2`, `flags`, `lib_path`) is not part of the function/class inventory.

**Unresolved gaps / caveats:**

- Cython constructor signatures are not inspectable at runtime; they are shown from the current workspace `.pyx` source (or the remaining `.pyx.in` template where used). If the installed `.so` was built from different Cython sources, those constructor declarations could differ (the installed pure-Python files were verified byte-identical to the tree during recon).
- The `QFile`/`QarFile` class docstrings in the installed build show a positional-first form inconsistent with the source; the keyword-only source signature was confirmed against runtime behavior, and the discrepancy is recorded in each class block.
- `use_kwargs` accepts `keys` in its constructor, but this build's implementation sets `self.keys = None` regardless; the optional key filtering documented in its docstring is not active.


(app-a-2)=
### A.2 qlat


**Name-set validation.**

- qlat-owned top-level callables: **325 functions + 39 classes = 364**, all 39 classes exported at package top level; no module-only classes remain (the 54 generated `Field{T}`/`SelectedField{T}`/`SelectedPoints{T}` classes were removed).
- Module-only qlat-owned functions: **47 function objects (46 distinct names; `is_initialized` is also exported from another module as a distinct object)** (included in groups with `qlat.<module>.<name>` names; 19 of them are the `qlat.vector_utils` legacy group 17).
- Total qlat-owned public functions documented: **372** (325 top-level + 47 module-only objects); total qlat-owned public classes: **39** (all top-level).
- Generic handles: `Field`, `SelectedField` and `SelectedPoints` are the only classes in their modules; `FieldBase`, `SelectedFieldBase` and `SelectedPointsBase` are documented with their full method tables, and the domain aliases (`GaugeField`, `GaugeTransform`, `GaugeMomentum`, `Prop`, `SelProp`, `PselProp`, `SpinProp`, `FermionField4d`, `CommMarks`) are convenience subclasses fixing dtype/multiplicity.
- Re-exported `qlat_utils` public callables (not counted here; in Section 1 (`qlat_utils`)): 378 (45 classes + 333 functions). Including them, `qlat` exposes 742 package-owned top-level callables.
- Validated against `qlat.c.__all__` (203 names = 172 functions + 26 classes + 5 data): every name is present at `qlat` top level as the identical object. The remaining top-level qlat-owned names are 153 functions and 13 classes not listed in `qlat.c.__all__` (supplied by the other qlat modules, both pure-Python and Cython), plus 19 further qlat-owned non-callable names (24 total minus the 5 in `qlat.c.__all__`). `qlat.field_type_dict` defines data only; `qlat.c` defines no callables of its own.
- Modules: 53 installed public submodules; 51 contain public callables, while `qlat.c` (aggregator) and `qlat.field_type_dict` (data) define none.

**Method coverage.**

- Classes with at least one public method (own or inherited): **34 of 39**; classes with none: `EigSystem`, `Inverter`, `InverterDwfFreeField`, `InverterGaugeTransform`, `ShuffledBitSet`.
- Sum of per-class public method names (non-dunder, including inherited, before deduplication): **805**.
- Method table rows emitted in this section (deduplicated via base-class cross-references, with full base-class tables): **306**.
- Inverter classes invoke inversion via the excluded operator dunder `__mul__`; this is noted in their purposes. Properties/attributes and all other operator dunders are outside the method tables by the stated convention.

**Signature coverage and provenance.**

- Function signatures: 372/372 from runtime `inspect.signature()`; no function/method signature gaps.
- Constructor signatures: 39/39 classes have a documented signature. 31 Cython classes use the workspace source `__init__`/`__cinit__`, including 5 implicit no-argument constructors (`FieldBase`, `SelectedFieldBase`, `SelectedPointsBase`, `CommPlan`, `Inverter`); 8 pure-Python classes use `inspect.signature()`. Cython-declared type annotations/`not None` constraints are omitted; defaults, keyword-only markers and `*args` are preserved.
- Classes with `*args` constructors state their accepted forms (transcribed from the dispatch code/source docstrings in the workspace `.pyx` files): `Geometry`, `FieldSelection`, `PointsSelection`, `SelectedShufflePlan`, `CurrentMoments`, `Field`, `SelectedField`, `SelectedPoints`, and the domain alias subclasses (`GaugeField`, `GaugeTransform`, `GaugeMomentum`, `Prop`, `SelProp`, `PselProp`, `SpinProp`, `FermionField4d`, `CommMarks`).
- `qlat` exports no public underscore-prefixed callables at top level (only dunder/module metadata), so none are added beyond the rules above.

**Limitations / unresolved gaps.** None found in names or signatures. The `*args` accepted-form lists are transcribed from the source dispatch code (not exhaustively exercised at runtime), and operator/dunder interfaces (for example `inverter * prop`, field assignment `@=`, and the NumPy buffer protocol) are intentionally excluded by the task's method convention. Module-local data/constants other than the top-level qlat-owned names in §2.18 and the `qlat.field_type_dict.__all__` data are not exhaustively enumerated, because this section inventories functions, classes and methods.

**Counts summary.**

- Owned top-level functions: 325
- Owned top-level classes: 39
- Added module-only functions: 47 function objects (46 distinct names)
- Added module-only classes: 0
- Total function rows: 372
- Classes with methods: 34
- Total method rows: 306
- Class blocks (individual): 39
- Top-level qlat-owned non-callable names: 24 (20 configuration/constants + 4 exported runtime-state names)

**Re-export note.** All `qlat_utils` public names re-exported by `qlat` (378 callables plus shared data) are documented in Section 1 (`qlat_utils`) and are intentionally not repeated here; only the three collisions (`q`, `c`, `utils_io`) are recorded in the introduction.

(app-a-3)=
### A.3 qlat_ref


**Coverage statement.** This section covers the complete public Python interface
of installed `qlat_ref` 1.22: all 96 entries of `qlat_ref.__all__` (81
callables, 14 modules, `NC`) plus every public module-level definition in the
14 modules, including the module-only RNG helpers and the 12 distinct
module-level public call paths not identical to a top-level binding.  Every
class is documented with constructor, bases, public attributes, operator
notes, and every public method (own and inherited); every function is listed
with its runtime signature and defining module, except that the three
top-level `fix_*` wrappers (defined in `qlat_ref.gauge`) share the
same-signature `qlat_ref.gauge_fixing` rows and are covered by the alias
note in §3.11 rather than by separate rows.  Signatures were taken
verbatim from `inspect.signature()` on the installed objects (no hand
transcription), preserving keyword-only markers, defaults and varargs.
Descriptions are grounded in the docstrings and `docs/qlat-ref/*.md`.

| Metric | Count |
|---|---:|
| `qlat_ref.__all__` entries | **96** = 10 classes + 71 function exports (70 ordinary + `_fix_gauge`) + 14 modules + 1 constant (`NC`) |
| Top-level callable exports | **81** (10 classes, 71 functions) |
| Top-level modules | **14** |
| Public callables defined in the 14 modules | **93** (10 classes + 82 non-underscore functions + exported `_fix_gauge`) |
| Module-only public function objects not top-level | **12** = 7 `qlat_ref.rng` helpers + 3 canonical `qlat_ref.gauge_fixing` drivers + 2 `qlat_ref.gauge` defaulted accessors |
| Module-only public classes | **0** (all 10 classes are top-level) |
| Function table rows in this section | **80** (68 rows matching top-level function-export objects + 3 `fix_*` rows serving the canonical `qlat_ref.gauge_fixing` drivers and the same-signature top-level wrappers + 7 RNG helper rows + 2 facade-accessor rows) |
| Classes with public methods | **10 / 10** |
| Total method rows in class tables | **107** (77 own/overridden + 30 inherited `FieldColorMatrix` rows: 10 each under `GaugeField`, `GaugeTransform`, `GaugeMomentum`) |
| Public module-level constants | **12** unique names (1 top-level `NC` + 11 module-only: 4 `rng`, 7 `cgfhmc`) |
| Modules defining `__all__` | **2** (`qlat_ref` 96 entries; `qlat_ref.gauge` 44 entries) |

**Alias and re-export accounting.**

- The 10 classes are defined in `base` (`Coordinate`, `Geometry`), `mat`
  (`ColorMatrix`), `field` (`FieldColorMatrix`, `FieldRealD`, `GaugeField`,
  `GaugeTransform`, `GaugeMomentum`), `gauge_action` (`GaugeAction`) and
  `rng` (`RngState`); every other module binding of those names is an alias
  and is not counted again.
- `qlat_ref.gauge.__all__` has 44 entries: 5 facade-local wrappers
  (`fix_gauge`, `fix_landau_gauge`, `fix_coulomb_gauge`,
  `get_gauge_functional`, `get_gauge_divergence`) and 39 re-exports (1
  constant `NC`, 35 other callables, and 3 underscore-prefixed names
  `_fix_gauge`, `_coordinate_from_index`, `_index_from_coordinate`).  It does
  not re-export HMC, smearing or Wilson-flow names.
- The 3 top-level `fix_*` names resolve to the facade wrappers (same
  signatures; forwarding to `gauge_fixing`).  The 3 `fix_*` rows in §3.4 are
  labeled `qlat_ref.gauge_fixing` and document the canonical drivers; they
  also stand for the same-signature top-level `qlat_ref.gauge` wrappers,
  which are named by the §3.11 alias note rather than given separate rows.
  The canonical drivers are counted among the 12 module-only function
  objects (7 RNG helpers + 3 drivers + 2 facade accessors).  The top-level
  `get_gauge_functional`/`get_gauge_divergence` resolve to the `observables`
  objects (required `dirs`); the facade wrappers with default `dirs` are the
  two facade-accessor rows.
- Other documented re-exports used by the API: `gm_apply_gauge_transformation`
  (`field`, re-exported by `hmc` and `gauge`), `get_gauge_action`
  (`gauge_action`, re-exported by `hmc` and `gauge`), and the array-bridge
  functions `get_link_array`/`get_site_array` (`observables`, re-exported by
  `gauge`).  All are listed once under their defining module.

**Exclusions.**

- Private helpers (all other leading-underscore module names) are excluded,
  including `base._coordinate_from_index`/`_index_from_coordinate` (also
  listed in `qlat_ref.gauge.__all__` but not in `qlat_ref.__all__`),
  `base._ALL_DIRS`/`_SPATIAL_DIRS`, `field._TIME_DIR`/`_TIME_AXIS` and its
  `_get_*`/`_save_*`/`_load_*` helpers, `rng._seed_bytes`/`_hash_with_input`/
  `_pack_state_words`/`_unpack_state`/`_K`/`_rotr`, `cgfhmc._get_*`, and
  `hmc_utils._VERBOSE` (logging switch, mentioned in the cross-check below).
- Private/dunder methods are excluded from method rows; per-class operator
  notes summarize the user-facing dunders (`__mul__`, `__rmul__`, `@=`, `[]`,
  buffer protocol, equality, pickling, etc.).
- Imported third-party modules (`numpy`, `math`, `struct`, `hashlib`, `os`)
  and internal imports between qlat_ref modules are excluded; they are not
  public topic-module APIs.  Intentional facade re-exports are accounted for
  above.  `qlat_ref.tests` is a historical test shim, not an installed public
  module entry (the 14 public modules are those in `__all__`).

**Cross-check against `qlat/tests/test_ref_interface_parity.py`.**  The
parity contract tables were checked against this inventory: all 46
`SHARED_FUNCTIONS` names and all 26 `EXTRAS` entries (including `NC`,
`_fix_gauge` and 24 functions) are present in `qlat_ref.__all__`; the 14
`TOPIC_MODULES` are exactly the module entries; the single `MODULE_EXTRAS`
entry (`("gauge_action", "get_gauge_action")`) is covered; all 10
`TYPE_INTERFACES` classes have their declared methods, attributes and dunders
documented (attributes in the class attribute lines, dunders in the operator
notes); and all 4 `TYPE_EXTRAS` members (`RngState.newtype`,
`RngState.reset`, `RngState.split_inplace`, `FieldColorMatrix.show_geo`) are
public method rows.  The shared signature contract is preserved: the 46
shared functions and inspectable type methods have qlat's parameter names,
kinds and defaults (including keyword-only markers), and the facade's
`get_gauge_functional`/`get_gauge_divergence` `dirs=(0, 1, 2, 3)` default is
the documented historical exception.  The 21 declared `DEVIATIONS` are
primarily behavioral (documented in the module docs), with the interface
consequences noted here: the array-level `get_unitarity_error` superset vs
`get_unitarity_error_typed`, plain-array input for smearing/Wilson flow,
single-process `glb_sum`/no MPI, CGFHMC's `is_reverse_test` raising
`NotImplementedError`, facade defaulted `dirs`, and `_fix_gauge`'s extra
iterated-field return.  The live interface-parity tests
(`test_ref_interface_parity.py`, 16 tests) passed in the fresh final task-250
default environment; the suite still collects 16 interface-parity tests. The current default
two-rank check ran only `tests/test_mpi.py` and reported **32 passed per rank**
(0.35/0.34 s); the full two-rank suite was not rerun. The task-262 Memory ownership refactor and non-plain vector fix direct
one-rank suite reports qlat **186 passed** (9.41 s default, 20.36 s CUDA, 20.91
s cudasupport; no subtest count in that direct environment), and its Nix
checks report **184 passed, 2 skipped, 564 subtests** (7.07/21.62/21.55 s), the
two skips being the sibling-tree static guards absent from a qlat-only build.
The full `--group tests` gate was not rerun for this refactor (**gate held**).
The previous task-262 external-memory and remaining view-API cleanup direct
one-rank suite reported qlat **186 passed, 564 subtests** (7.84/7.87/7.88 s),
and its Nix checks reported 184 passed, 2 skipped, 564 subtests
(7.16/21.99/21.94 s). The previous task-262 API/static audit and
MemoryView/view/geometry cleanup direct one-rank suite reported qlat **185
passed** (7.88 s default, 20.19 s CUDA, 20.75 s cudasupport; no subtest count
in that direct environment), and its Nix checks reported 183 passed, 2 skipped,
564 subtests (7.13/21.90/22.00 s), with its gate at 404.3 s. Historical
task-262 memory-device
Nix checks were 182+2 skipped/564 (7.07/21.76/21.80 s), direct 184 passed, 564
subtests (7.79/20.57/22.70 s), and its earlier two-rank run 184 passed, 566
subtests per rank in both default and CUDA builds (13.31/13.14 s default;
23.89/23.91 s CUDA); the historical inline-policy direct suite was not rerun
and the earlier task-262 public-surface direct one-rank default run reported
**184 passed** in 7.74 s (no subtest count in that environment); the
earlier task-262 follow-up reported 184 passed, 564 subtests
at one rank (8.07 s default, 23.12 s CUDA); a task-243 two-rank run
before the 10 geometry tests reported 174 passed per rank at two ranks with no
subtest counts available in that environment.  The inventory was checked
mechanically against its contract tables (all shared names, extras, topic
modules, type interfaces and type extras represented).

(app-a-4)=
### A.4 Cross-package reconciliation

The counts above are the counts supplied by the three package sections. They are **row counts** (one per table row) or labeled object counts, not an undifferentiated count of unique Python objects; the notes below reconcile rows, objects, shared tables, and aliases without inventing new totals.

| Package | Function rows | Public classes | Method rows | Basis and alias accounting |
|---|---:|---:|---:|---|
| `qlat_utils` | 394 | 48 | 187 | 333 top-level + 61 module-only function objects, and 45 top-level + 3 module-only classes. The 187 method rows cover 274 class–method pairs (253 defined on the class + 21 inherited from `dict`/JSON bases): 18 concrete `ElemType` subclasses share one 5-row table (saving 85 rows), the single `LatData` class uses the 33-row table, and `DataType` contributes a 4-row table. `qlat_utils.c.__all__` (153 functions + 32 classes + 2 data) is a re-export manifest and adds no rows. |
| `qlat` (owned APIs only) | 372 | 39 | 306 | 325 top-level + 47 module-only qlat-owned function objects (46 distinct names); all 39 qlat-owned classes are top-level (the 54 generated module-only classes are removed). The 306 rows cover 805 per-class public method names before deduplication, via full base-class tables and cross-references. The 378 re-exported `qlat_utils` callables and shared data are documented in Section 1 and are not counted or repeated here. |
| `qlat_ref` | 80 | 10 | 107 | 80 rows = 68 rows matching top-level function-export objects + 3 `fix_*` rows (labeled `qlat_ref.gauge_fixing`, serving the canonical drivers and, by identical signature, the top-level `qlat_ref.gauge` wrappers) + 7 `qlat_ref.rng` helper rows + 2 `qlat_ref.gauge` defaulted-accessor rows. The rows (plus alias notes for the 3 wrapper objects) cover the 93 public callables defined in the 14 modules (10 classes + 82 non-underscore functions + `_fix_gauge`): the 12 module-only function objects are 7 RNG helpers + 3 canonical `gauge_fixing.fix_*` drivers + 2 facade accessors, where the 3 canonical drivers share names with the top-level forwarding wrappers and the 2 accessors share names with the top-level `observables` functions; the 2 accessor rows are labeled `qlat_ref.gauge`, and the wrappers share the canonical rows rather than adding duplicate rows. 107 method rows include 30 inherited `FieldColorMatrix` rows (10 each under `GaugeField`, `GaugeTransform`, and `GaugeMomentum`). |
| **All three** | **846** | **97** | **600** | Row totals: 394+372+80 function rows, 48+39+10 classes, 187+306+107 method rows. |

Cross-package alias rules used in these counts:

- `qlat_utils` is canonical. Its 378 top-level callables (45 classes + 333 functions) are the same objects at the `qlat` top level and are counted only in Section 1. The 25 `qlat_utils`-origin non-callable data names shared at top level are likewise documented once (§1.18), and `qlat` counts only its own 24 data names (§2.18). The two non-callable totals therefore reconcile to `qlat`'s 49 public top-level data names (24 + 25).
- The three `qlat_utils`/`qlat` collisions (`q`, `c`, `utils_io`) are different objects in the two packages and are documented in Section 2's package notes; they are not counted as re-exports of each other.
- `qlat_ref` is independent and pure-NumPy. Its 10 classes are each defined in one module; every other module binding of those names is an alias and is not counted again. Its `qlat_ref.gauge` facade has 44 `__all__` entries (5 facade-local wrappers + 39 re-exports) and is accounted for in §3.11 and Appendix A.3; no HMC, smearing, or Wilson-flow names are re-exported there.
- The row totals (846 functions, 97 classes, 600 methods) are the sums of the package-section rows. They should not be read as a count of unique objects across the three packages, because packages intentionally mirror names (for example `Geometry`, `ColorMatrix`, `RngState`, `GaugeField`, `GaugeAction`, `FieldRealD`) and because base-class cross-references make some rows stand for multiple class methods.
