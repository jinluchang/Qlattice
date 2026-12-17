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
   FieldRealD

   SelectedFieldBase
   SelectedFieldRealD

   SelectedPointsBase
   SelectedPointsRealD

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

The tests are a standard-library ``unittest`` suite in ``qlat/tests/`` — **5
test modules, 152 tests** (45 + 16 + 25 + 15 + 51); ``test_lat_data.py`` has
51 tests, including 8 static guard tests / 21 subtests that pass against the
headers. In the fresh task-88 rebuilt Nix environment the suite reports
**152 passed** at one rank with **564 subtests**, and **152 passed per rank**
at two ranks with **566 subtests per rank** (the extra two are rank-dependent
subtests in ``test_lat_data.py``); 0 skipped at both ranks. The modules cover: numerical parity
against the pure-NumPy ``qlat_ref`` (``test_ref_parity.py``), interface parity
(``test_ref_interface_parity.py``), MPI helpers and geometry
(``test_mpi.py``), the import guard itself (``test_path_guard.py``), and
LatData coverage in ``test_lat_data.py`` (exports and the ``DataType`` API,
``bcast``/``glb_sum`` collectives, collective load,
PointsSelection/SelectedPoints adapters, ``contract_*`` wrappers, and the
Cython/C++ static guards, including enum-order, underlying-type and
member-name pickle/string-policy checks and the
member-name-only canonical-string policy).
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
``N`` ranks and the suite derives ``total_site`` from it), so the whole suite
also passes at two ranks.  ``tests/test_mpi.py`` branches on
``q.get_num_node()`` instead of skipping, so its 25 tests run at both one and
two ranks.  For a plain pip install without the test extra (no xdist), the
equivalent override is ``-o addopts= -o required_plugins= -p no:cacheprovider``.

Without the test extra the identical suite runs on the standard library::

    cd qlat
    python3 -m unittest discover -s tests -t . -v

or, from the repository root::

    python3 -m unittest discover -s qlat/tests -t qlat -v

Measured in the fresh task-88 rebuilt Nix environment: the install check
reports **152 passed + 564 subtests** in 5.25 s.  The one-rank default
``python3 -m pytest`` reports **152 passed** (0 skipped; 5.96 s), and ``-v``
also reports **564 subtests passed** (5.97 s).  At two ranks, ``pytest``
reports **152 passed per rank** (4.65/4.65 s; ``-v``: **152 passed + 566
subtests per rank** in 4.85/4.86 s; 0 skipped at both ranks).
``unittest discover`` reports **152 run, OK (skipped=0)** in 2.901 s.
``python3 -O -m pytest -v`` reports **152 passed, 1 warning, 564 subtests**
(6.16 s); ``tests/test_mpi.py`` reports **25 passed, 37 subtests** at both one
and two ranks; and the static guard selection reports **8 passed, 21
subtests** in 3.78 s. There are no rank-dependent or ``qlat_ref``-import skips.
The parity modules import ``qlat_ref``
unconditionally, so a missing package is a collection error rather than a skip.

The nix derivation runs the same suite as an install check with
``pytestCheckHook`` + pytest + pytest-xdist (plus ``mpiCheckPhaseHook``), so a
failing test fails the nix build; the ``-pypi`` variants skip the check because
the released sdists carry no ``tests/``.  In the ``./scripts`` flow,
``./scripts/qlat-tests.sh`` runs the suite in the configured prefix (do not
confuse it with ``./scripts/qlat-test.sh``, which runs a single example).
