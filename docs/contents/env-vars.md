# Environment variables

- `q_end_time`

  Program finish time in seconds since epoch.

  Used when `check_time_limit()`. Possible setting can be: `export q_end_time="$(($(date +%s) + 12 * 60 * 60))"` or `export q_end_time=$SLURM_JOB_END_TIME` for jobs run for at most 12 hours.

  Default is empty.

  `q_time_limit`

  Total running time of program in seconds.

  Used when `check_time_limit()`, but will be overrided if `q_end_time` is set.

  Default is `43200`.

- `q_time_budget`

  Default budget time in seconds. Possible setting can be `export q_budget=$((1 * 60 * 60))`

  Used when `check_time_limit()`.

  Default is `900`.

- `q_field_init`

  Control how field objects' data are initialized.

  Choices are `fast` (default), `zero`, `random`.

- `q_mem_cache_max_size`

  Memory cache size in MB (per processes) for `qlat::vector` allocation.

  Default is `512` MB.

  The public MemType/low-level allocation helpers are in the installed minimal
  `memory.h`; `MemCache` and the cache/tuning declarations (`get_mem_cache`,
  `get_mem_cache_max_size`, `get_mem_chunk_size`, `get_chunked_mem_size`,
  `get_alloc_mem_max_size`, `get_effective_alignment`, `get_mem_stats`) live in
  the non-installed `qlat-utils/qlat_utils/lib/memory-internal.h`. `vector.h`
  includes `memory.h`.

- `q_mem_cache_max_size_acc`

  Memory cache size in MB (per processes) for `qlat::vector` allocation with `mem_type=MemType::Acc`.

  In CUDA/HIP builds (`QLAT_USE_ACC` defined) the Acc copy of a `MemType::Both`
  container uses this cache size and the existing Acc cache; its Cpu copy uses
  `q_mem_cache_max_size` and the Cpu cache. In CPU-only builds (`QLAT_USE_ACC`
  undefined) Both has no Acc copy and maps to the Cpu cache and size. There is
  no `q_mem_cache_max_size_both` and no separate Both cache.

  Default is the same as `q_mem_cache_max_size`.

- `q_alloc_mem_max_size`

  Maximum allocated memory size in MB (per processes) for combined `qlat::vector` and `qlat::vectorGeneric` allocation. Cache size will be reduced when this limit is reached.

  Default is `256 * 1024` MB.

- `q_mem_type_comm_use_acc`

  If value is `true`, then the `MemType::CommAcc` memory will be allocated as the type `MemType::Acc`.

  Default is `true`.

- `q_alignment`

  Alignment in bytes used for the `qlat::vector` memory buffers (and therefore for the data of `Field`, `SelectedField`, ...). Must be a nonzero power of two.

  Default is `256`.

  A value below the element type's `alignof` is raised to it, so e.g. `q_alignment=16` cannot under-align `FieldT<WilsonMatrix>` (whose elements are 256-byte aligned); lowering it is only useful to shrink the padding for weakly aligned payloads. The allocation size is rounded up to a multiple of the applied alignment (required by `std::aligned_alloc`).

- `q_alignment_comm`

  Same as `q_alignment`, but for `MemType::Comm` (MPI send/receive buffers).

  Default is the value of `q_alignment` (`256`).

  In `QLAT_USE_ACC` builds the related knobs `q_alignment_cpu`, `q_alignment_acc` and `q_alignment_comm_acc` are also available, each defaulting to `q_alignment`. The former `q_alignment_uvm`, `q_mem_chunk_size_uvm` and `q_mem_cache_max_size_uvm` variables were removed with the unified-memory `MemType`; setting them has no effect.

  There is no `q_alignment_both`, `q_mem_chunk_size_both` or other `_both`
  memory knob: `MemType::Both` reuses the existing Cpu and Acc alignment,
  chunk-size and cache settings (and the existing Cpu/Acc caches). `get_alignment` rejects Both in all builds (`qassert(mem_type != MemType::Both)`), with no Both forwarding. The tuning/cache helpers `get_mem_chunk_size`, `get_mem_cache_max_size`, `get_mem_cache` and `MemCache::init` are declared `API` in non-installed `qlat-utils/qlat_utils/lib/memory-internal.h` and defined out-of-line in `lib/vector.cpp`; they reject dual Both (`qassert(not is_both_dual_mem_type)`) while CPU-only Both maps to Cpu through `get_storage_mem_type`. Low-level alloc/free/copy/set/memset and the internal `MemCache`
  add/del/gc reject Both in all builds.

- `q_num_threads`

  Number of OpenMP threads (will be overrided by `OMP_NUM_THREADS`). Possible setting can be `export OMP_NUM_THREADS=16` number should be adjusted by number of cores.

  Default is `2`.

- `q_acc_num_threads`

  Number of `qacc` threads.

  Default is `32`.

- `q_verbose`

  Level of verbosity. Need to be more than `0` for the timing info to be shown automatically. Possible setting can be: `export q_verbose=2`

  Default is `-1`.

- `q_timer_mini_auto_display`

  Minimum time between auto-display of timer information summary.

  Default is `5.0 * 60.0`.

- `q_timer_mini_auto_show`

  Minimum run time for a function for its information to be shown when it start or stop.

  Default is `1.0`.

- `q_timer_max_always_show`

  Maximum number of times to always show function start or stop.

  Default is `2`.

- `q_timer_max_func_name_len`

  Maximum length for a function name before truncation.

  Default is `75`.

- `q_malloc_mmap_threshold`

  In unit of bytes.

  Default is empty. It does not alter the system setting. Possible setting can be `export q_malloc_mmap_threshold=8192`.

- `q_mk_id_node_in_shuffle_seed`

  Seed for initializing `id_node_in_shuffle`.

  Default is `4`. If start with `"seed_"`, then will be random initialization. Otherwise will be viewed as an int and used as `step_size`.

- `q_qar_multi_vol_max_size`

  Maximum size of a `qar` file in bytes. If the total size of the folder is larger, a multi-volume `qar` file will be created.

  Default is `500L * 1000L * 1000L * 1000L` (500 GB). If `q_qar_multi_vol_max_size` is negative, the size is unlimited.

  Note, `qar` never splits a single file into multiple `qar` volume. The limit may be exceeded due to the header size or a single file being too large.

- `q_write_par_limit`

  Default is `16`.

- `q_read_par_limit`

  Default is `16`.

- `q_fftw_plan_flag`

  Default is `estimate`. Possible values include `estimate`, `measure`.

- `q_mpi_alltoallv_type`

  Default is `custom`. Possible values include `native`, `custom`.

- `q_mpi_alltoallv_max_parallel_transfer`

  Default is `128`. Number of maximum parallel transfer in `mpi_alltoallv`.

- `q_default_mem_type`

  Default is `cpu` in **all** builds, including CUDA/HIP. Possible values are
  `cpu`, `acc`, `comm` and `comm_acc`; `both` is rejected as a process
  default (`q_default_mem_type=both` fails with
  `q_default_mem_type=both is not supported; Both is explicit-only`) and
  removed/invalid names such as `uvm` are rejected (`RuntimeError:
  read_mem_type: invalid mem_type '<value>'; expected one of cpu, acc, both,
  comm, comm_acc`). `MemType` has five values
  (`Cpu=0, Acc=1, Both=2, Comm=3, CommAcc=4, SIZE=5`); the former
  unified-memory `Uvm` member was removed (an ABI break for prebuilt code).
  `MemType::Both` is a container label: `box`/`boxGeneric` default to `Both`
  (empty and value constructors), while `vector`/`vectorGeneric` keep
  `get_default_mem_type()` and do not gain an implicit Both default. The
  `FieldT`/`SelectedFieldT`/`SelectedPointsT` payloads (and the generic
  `Field`/`SelectedField`/`SelectedPoints` handles) and `LatData` default to
  `Cpu`; `set_mem_type` on those handles changes only the payload, and
  geometry boxes are always `Both`. Selection metadata (`PointsSelection::xgs`
  and the four `FieldSelection` members) defaults to
  `selection_metadata_mem_type()`: `Both` on CUDA/HIP and explicit `Cpu` on
  CPU-only builds. External managed pointers are not a qlat `MemType`:
  `check_mem_type` reports only `Cpu`/`Acc` and rejects managed pointers with
  tagged `RuntimeError: check_mem_type: managed memory is not a qlat MemType;
  use Cpu, Acc or Both`; the raw `qacc_MallocManaged`/`qacc_MemcpyDefault`/
  `qacc_MemoryTypeManaged` pass-through macros remain in `qacc-translator.h`,
  and qlat itself does not call `qacc_MallocManaged`. `Both` is explicit-only
  and used carefully — on CUDA/HIP it is dual Cpu+Acc storage (2x memory) —
  for constant matrix boxes (`SpinMatrixConstantsT`/`ColorMatrixConstants`),
  selection metadata, geometry
  tables (`geo_to_nv`'s `Nv`/`nv`/`mv`, host-filled then `sync_to_acc` on
  CUDA, `Cpu` on CPU-only) and geometry boxes. In CUDA/HIP builds a
  default-`Both` box is dual Cpu+Acc, so write host data before constructing
  the box (or construct an explicit `Acc` box): host writes through an
  already-constructed box update only the CPU copy until sync. `prop_smear`
  fills `mom_factors_v` before constructing `mom_factors`. `LatData` is
  host-only `Cpu` (a legacy explicit non-Cpu label is staged to `Cpu` on use)
  and has no Python memory-type API; Python field/selection handles control
  the type with `set_mem_type(str)` / `get_mem_type()` and report the
  C++-backed host-view pin through `view_count`. A live view pins the shared
  slot: C++ field/selection assignment/move/init and selection
  share/replacement preflights throw tagged `BufferError` only when the
  operation would release the **last** reference to a viewed slot (dropping a
  shared reference is allowed;
  `test_shared_viewed_selection_metadata_replacement_succeeds`), many Cython
  structural helpers check `get_view_count() > 0` unconditionally and
  `LatData` mutators always raise while `view_count > 0`; in-place writes under
  a view remain allowed. Cheap copies preserve `Both`/explicit `Acc`(GPU)/`Cpu`
  and map `Comm`/`CommAcc` sources to `Cpu`; split output is `Acc`
  only for an explicit `Acc` source on GPU builds, merge output only for all
  explicit `Acc` inputs, and the selected-shuffle auto destination is `Acc`
  only for uniform explicit-`Acc` non-empty sources else `Cpu`; non-plain
  `vector`/`box` accept only `Cpu`/`Comm`. Known residual
  limitations: legacy `qlat/qlat/include/qlat/vector_utils/` helpers use
  explicit `Cpu`/`Acc` storage and have no managed staging, and are not
  migrated to `Both` for payloads; raw
  host-pointer extraction in `vector_utils`/MPI/QUDAs paths remains follow-up;
  external non-owned payloads (`adopt_external`, `set_field_from_pointer`,
  `FieldG` raw-pointer aliases) are non-owning and `Memory::set_mem_type`
  refuses external memory; no HIP toolchain was available. `get_alignment(Both)` and
  the other tuning helpers still reject Both.

## Useful options

- `OMP_STACKSIZE=8M` OpenMP option for setting per thread stack size.

- `--debug-signals` **Grid option** for intercept some errors.
