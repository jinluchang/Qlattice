"""
MPI and geometry invariants of :mod:`qlat` itself.\n
This module is the only part of the suite that tests ``qlat`` without the
reference package: it pins the contract the rest of the library (and every
``examples-py/`` script) relies on, at whatever rank count the run uses.\n
Two classes exercise the rank-sensitive geometry and collective invariants.
Every method runs at every rank count; nothing is skipped:\n
- :class:`TestSingleNodeInvariants` checks the properties that are *definitions*
  of the single-process case (``id_node == 0``, ``size_node == 1x1x1x1``, the
  local and global coordinates coincide) and asserts the matching decomposition
  relations when more ranks are present;\n
- :class:`TestDistributedInvariants` checks the properties that are nontrivial
  under a real decomposition: the per-rank identity, the volume product, the
  contiguous and exhaustive split of ``q.get_distributed_range``, the
  ``glb_sum`` reductions and the collective file round-trip.  On a single-rank
  run these methods assert the same relations in their one-rank form.\n
The multi-rank cases are exercised by running the suite under ``mpiexec``; the
tests themselves branch on ``q.get_num_node()`` instead of skipping.\n
Collective I/O
--------------
``GaugeField.save``/``load`` are collective -- they communicate over
``q.get_comm()`` -- so every rank saves and loads; a rank-0-only call deadlocks.
The temporary directory is created by rank 0 and broadcast, so all ranks agree
on the path.\n
Run with::
    python3 -m unittest tests.test_mpi -v
    mpiexec -n 2 --oversubscribe --bind-to none python3 -m unittest tests.test_mpi -v
"""

import itertools
import unittest

import numpy as np

import qlat as q

from .helpers import (
    SEED,
    begin_mpi_once,
    collective_tmp_path,
    gather_site_major_array,
    get_geometry,
    get_max_difference,
    get_size_node,
    get_total_site,
    remove_tmp_dir,
)

### -------------------------------------------------------------------

def setUpModule():
    """Start MPI once for the whole module.\n
    Guarded through :func:`tests.helpers.begin_mpi_once` so it is a no-op when
    another module of the suite already started the session, and there is no
    ``tearDownModule``: a ``begin -> end -> begin`` cycle aborts in the C++ layer.
    """
    begin_mpi_once()

### -------------------------------------------------------------------

class TestMpiSessionInvariants(unittest.TestCase):
    """Facts about the MPI session that must hold at every rank count."""

    def test_mpi_is_initialised(self):
        self.assertTrue(q.is_initialized())

    def test_rank_identity_matches_the_communicator(self):
        # q.get_comm() is the communicator qlat's own collectives use; the guide
        # in AGENTS.md requires comm.rank == q.get_id_node() because the qlat node
        # order differs from MPI_COMM_WORLD for some Grid layouts.
        comm = q.get_comm()
        self.assertEqual(comm.rank, q.get_id_node())
        self.assertEqual(comm.size, q.get_num_node())

    def test_rank_is_in_range(self):
        self.assertGreaterEqual(q.get_id_node(), 0)
        self.assertLess(q.get_id_node(), q.get_num_node())

    def test_num_node_matches_the_product_of_size_node(self):
        size_node = get_size_node()
        self.assertEqual(len(size_node), 4)
        self.assertEqual(int(np.prod(size_node)), q.get_num_node())

    def test_collective_comm_agrees_with_the_session(self):
        comm, id_node, num_node = q.get_collective_comm("qlat-tests")
        self.assertEqual(num_node, q.get_num_node())
        self.assertEqual(comm.size, q.get_num_node())
        self.assertEqual(comm.rank, q.get_id_node())
        self.assertEqual(id_node, q.get_id_node())

### -------------------------------------------------------------------

class TestSingleNodeInvariants(unittest.TestCase):
    """The single-process case and its rank-decomposition counterpart.\n
    At one rank local and global coincide; at several ranks the same relations
    hold with the rank count substituted.  Every method runs at every rank.
    """

    def setUp(self):
        self.geo, self.geo_ref = get_geometry()

    def test_decomposition_matches_the_rank_count(self):
        size_node = get_size_node()
        local_site = self.geo.local_site.to_list()
        total_site = self.geo.total_site.to_list()
        coor_node = self.geo.coor_node.to_list()
        if q.get_num_node() == 1:
            self.assertEqual(q.get_id_node(), 0)
            self.assertEqual(size_node, (1, 1, 1, 1))
            self.assertEqual(local_site, total_site)
            self.assertEqual(self.geo.node_site.to_list(), total_site)
            self.assertEqual(coor_node, [0, 0, 0, 0])
            return
        self.assertEqual(int(np.prod(size_node)), q.get_num_node())
        for axis in range(4):
            self.assertGreaterEqual(size_node[axis], 1)
            self.assertEqual(
                local_site[axis] * size_node[axis],
                total_site[axis],
                f"axis {axis}: {local_site} * {size_node} != {total_site}",
            )
            self.assertGreaterEqual(coor_node[axis], 0)
            self.assertLess(
                coor_node[axis],
                size_node[axis],
                f"axis {axis}: coor_node {coor_node} must be below size_node"
                f" {size_node}",
            )

    def test_local_array_covers_the_local_lattice(self):
        gf = q.GaugeField(self.geo)
        gf.set_rand(q.RngState(SEED), 0.5, 1)
        local = np.asarray(gf)
        self.assertEqual(local.shape[0], self.geo.local_volume)
        gathered = gather_site_major_array(gf)
        self.assertEqual(gathered.shape[0], self.geo.total_volume)
        if q.get_num_node() == 1:
            self.assertEqual(self.geo.local_volume, self.geo.total_volume)
            self.assertEqual(get_max_difference(gathered, local), 0.0)

    def test_geometry_belongs_to_the_whole_session(self):
        self.assertEqual(self.geo.num_node, q.get_num_node())
        self.assertEqual(self.geo.id_node, q.get_id_node())
        self.assertTrue(self.geo.is_only_local)

### -------------------------------------------------------------------

class TestDistributedInvariants(unittest.TestCase):
    """The decomposition case: a real split of the lattice, or its one-rank form.\n
    Under ``mpiexec -n N`` (``N >= 2``) the strict-subset and cross-rank
    assertions are active; at one rank the same relations reduce to the
    single-block identity.  Every method runs at every rank.
    """

    def setUp(self):
        self.geo, self.geo_ref = get_geometry()

    def test_node_owns_its_lattice_share(self):
        coor_node = self.geo.coor_node.to_list()
        size_node = [int(x) for x in q.get_size_node().to_list()]
        if q.get_num_node() == 1:
            self.assertEqual(self.geo.local_volume, self.geo.total_volume)
            self.assertEqual(coor_node, [0, 0, 0, 0])
            self.assertEqual(size_node, [1, 1, 1, 1])
            return
        self.assertLess(
            self.geo.local_volume, self.geo.total_volume, "the lattice is not split"
        )
        for axis in range(4):
            self.assertGreaterEqual(coor_node[axis], 0)
            self.assertLess(
                coor_node[axis],
                size_node[axis],
                f"axis {axis}: coor_node {coor_node} must be below size_node"
                f" {size_node}",
            )

    def test_local_volumes_multiply_to_the_total(self):
        # Independent of the decomposition: every site is owned exactly once.
        self.assertGreater(self.geo.local_volume, 0)
        self.assertEqual(
            self.geo.local_volume * q.get_num_node(), self.geo.total_volume
        )
        self.assertEqual(
            int(np.prod(self.geo.total_site.to_list())), self.geo.total_volume
        )

    def test_local_site_times_size_node_is_the_total_site(self):
        local_site = self.geo.local_site.to_list()
        size_node = q.get_size_node().to_list()
        total_site = self.geo.total_site.to_list()
        for axis in range(4):
            self.assertEqual(
                local_site[axis] * size_node[axis],
                total_site[axis],
                f"axis {axis}: {local_site} * {size_node} != {total_site}",
            )
        self.assertEqual(self.geo.node_site.to_list(), local_site)

    def test_the_first_local_site_is_the_nodes_origin(self):
        # The decomposition is node-ordered and contiguous, so the local index 0
        # of a rank maps to the global coordinate ``coor_node * node_site`` --
        # which is (0, 0, 0, 0) on rank 0 and the rank's own block elsewhere.
        coor_node = self.geo.coor_node.to_list()
        node_site = self.geo.node_site.to_list()
        expected = [coor_node[axis] * node_site[axis] for axis in range(4)]
        self.assertEqual(self.geo.coordinate_from_index(0).to_list(), [0, 0, 0, 0])
        self.assertEqual(self.geo.g_coordinate_from_index(0).to_list(), expected)

    def test_local_arrays_are_the_local_volume(self):
        gf = q.GaugeField(self.geo)
        gf.set_rand(q.RngState(SEED), 0.5, 1)
        self.assertEqual(np.asarray(gf).shape[0], self.geo.local_volume)
        # The global reconstruction must be the whole lattice, on every rank.
        self.assertEqual(gather_site_major_array(gf).shape[0], self.geo.total_volume)

    def test_glb_sum_reduces_to_the_rank_count(self):
        self.assertEqual(int(q.glb_sum(1)), q.get_num_node())
        self.assertEqual(float(q.glb_sum(1.0)), float(q.get_num_node()))
        self.assertEqual(float(q.glb_sum(1 + 0j).real), float(q.get_num_node()))

    def test_glb_sum_applies_elementwise_to_arrays(self):
        expected = np.ones((2, 3)) * q.get_num_node()
        self.assertEqual(get_max_difference(q.glb_sum(np.ones((2, 3))), expected), 0.0)

    def test_bcast_py_reaches_every_rank(self):
        value = {"id_node": q.get_id_node()} if q.get_id_node() == 0 else None
        broadcast = q.bcast_py(value, 0)
        self.assertEqual(broadcast, {"id_node": 0})

    def test_distributed_range_splits_the_whole_range(self):
        # Contiguous, node-ordered and exhaustive: the documented guarantee.
        for total in (0, 1, 7, 10, 13):
            with self.subTest(total=total):
                spans = [
                    q.get_distributed_range(total, i, q.get_num_node())
                    for i in range(q.get_num_node())
                ]
                for start, end in spans:
                    self.assertGreaterEqual(start, 0)
                    self.assertGreaterEqual(end, start)
                    self.assertLessEqual(end, total)
                self.assertEqual(
                    list(spans[0]),
                    [0, spans[0][1]],
                    f"total={total}: the first span must start at 0",
                )
                for previous, following in itertools.pairwise(spans):
                    self.assertEqual(previous[1], following[0])
                self.assertEqual(spans[-1][1], total)
                self.assertEqual(
                    [x for start, end in spans for x in range(start, end)],
                    list(range(total)),
                    f"total={total}: the spans must cover the range exactly once",
                )

    def test_collective_file_round_trip(self):
        # save/load are collective, so every rank calls both; the file must hold
        # the global field, not this rank's slab.
        gf = q.GaugeField(self.geo)
        gf.set_rand(q.RngState(SEED + "-io"), 0.5, 1)
        directory, path = collective_tmp_path("roundtrip.lat")
        try:
            gf.save(path)
            q.sync_node()
            loaded = q.GaugeField(self.geo)
            loaded.load(path)
            q.sync_node()
        finally:
            remove_tmp_dir(directory)
        self.assertLessEqual(
            get_max_difference(
                gather_site_major_array(loaded), gather_site_major_array(gf)
            ),
            1e-13,
        )

### -------------------------------------------------------------------

class TestMpiAutoError(unittest.TestCase):
    """Generic collective error agreement at one and several ranks."""

    def test_no_error_returns_empty_everywhere(self):
        self.assertEqual(q.mpi_auto_error(), "")
        self.assertEqual(q.mpi_auto_error("", priority=123), "")

    def test_rank_errors_are_agreed(self):
        rank = q.get_id_node()
        message0 = "ValueError: rank 0 failure"
        self.assertEqual(q.mpi_auto_error(message0 if rank == 0 else ""), message0)
        if q.get_num_node() > 1:
            message1 = "TypeError: rank 1 failure"
            self.assertEqual(q.mpi_auto_error(message1 if rank == 1 else ""), message1)
        else:
            self.assertEqual(q.mpi_auto_error(""), "")

    def test_highest_priority_wins(self):
        rank = q.get_id_node()
        num_node = q.get_num_node()
        if rank == 0:
            local, priority = "TypeError: low priority", 1
        elif rank == 1:
            local, priority = "ValueError: high priority", 7
        else:
            local, priority = "", 0
        expected = (
            "ValueError: high priority" if num_node > 1 else "TypeError: low priority"
        )
        self.assertEqual(q.mpi_auto_error(local, priority=priority), expected)

    def test_tie_uses_lowest_rank(self):
        rank = q.get_id_node()
        if rank == 0:
            local, priority = "RuntimeError: rank zero tie", 5
        elif rank == 1:
            local, priority = "ValueError: rank one tie", 5
        else:
            local, priority = "", 0
        self.assertEqual(
            q.mpi_auto_error(local, priority=priority),
            "RuntimeError: rank zero tie",
        )

    def test_empty_error_ignored_even_with_high_priority(self):
        rank = q.get_id_node()
        if rank == 0:
            local, priority = "TypeError: real error", 1
        else:
            local, priority = "", 1000
        self.assertEqual(
            q.mpi_auto_error(local, priority=priority),
            "TypeError: real error",
        )

    def test_exact_message_and_empty_message_payload(self):
        rank = q.get_id_node()
        message = "ValueError: colon:inside\nsecond line\t中文"
        self.assertEqual(
            q.mpi_auto_error(message if rank == 0 else "", priority=4),
            message,
        )
        empty_message = "RuntimeError: "
        self.assertEqual(
            q.mpi_auto_error(empty_message if rank == 0 else "", priority=3),
            empty_message,
        )

    def test_long_message_is_preserved(self):
        rank = q.get_id_node()
        message = "ValueError: " + "long-error-" * 100000
        self.assertEqual(q.mpi_auto_error(message if rank == 0 else ""), message)

### -------------------------------------------------------------------

class TestGeometryIsConsistentWithTheSession(unittest.TestCase):
    """The geometry contract that holds at every rank count."""

    def setUp(self):
        self.geo, self.geo_ref = get_geometry()

    def test_geometry_matches_the_session(self):
        self.assertEqual(self.geo.num_node, q.get_num_node())
        self.assertEqual(self.geo.id_node, q.get_id_node())
        self.assertEqual(self.geo.total_site.to_list(), list(get_total_site()))
        self.assertEqual(self.geo.size_node.to_list(), list(get_size_node()))

    def test_volume_definitions_are_consistent(self):
        total_site = self.geo.total_site.to_list()
        self.assertEqual(self.geo.total_volume, int(np.prod(total_site)))
        self.assertEqual(self.geo.spatial_volume, int(np.prod(total_site[:3])))
        self.assertEqual(
            self.geo.local_volume * self.geo.num_node, self.geo.total_volume
        )

    def test_coordinate_maps_round_trip(self):
        for index in range(self.geo.local_volume):
            with self.subTest(index=index):
                coordinate = self.geo.coordinate_from_index(index)
                self.assertEqual(self.geo.index_from_coordinate(coordinate), index)
                global_coordinate = self.geo.g_coordinate_from_index(index)
                self.assertEqual(
                    self.geo.index_from_g_coordinate(global_coordinate), index
                )
                self.assertEqual(
                    self.geo.coordinate_g_from_l(coordinate).to_list(),
                    global_coordinate.to_list(),
                )
                self.assertEqual(
                    self.geo.coordinate_l_from_g(global_coordinate).to_list(),
                    coordinate.to_list(),
                )

    def test_global_coordinates_are_within_the_lattice(self):
        total_site = self.geo.total_site.to_list()
        for index in range(self.geo.local_volume):
            with self.subTest(index=index):
                coordinate = self.geo.g_coordinate_from_index(index).to_list()
                for axis in range(4):
                    self.assertGreaterEqual(coordinate[axis], 0)
                    self.assertLess(coordinate[axis], total_site[axis])

    def test_global_coordinates_are_disjoint_across_ranks(self):
        # Every rank owns a different set of global sites; together they are the
        # whole lattice.  Checked with a sum over the ranks, which is what any
        # gather in the suite relies on.
        marker = np.zeros(self.geo.total_site.to_list(), dtype=np.int64)
        for index in range(self.geo.local_volume):
            coordinate = tuple(self.geo.g_coordinate_from_index(index).to_list())
            marker[coordinate] = 1
        marker = np.asarray(q.glb_sum(marker))
        self.assertEqual(int(marker.sum()), self.geo.total_volume)
        self.assertEqual(int(marker.min()), 1, "a site is owned by no rank")
        self.assertEqual(int(marker.max()), 1, "a site is owned by two ranks")

    def test_xg_array_matches_the_local_volume(self):
        xg_arr = self.geo.xg_arr()
        self.assertEqual(xg_arr.shape, (self.geo.local_volume, 4))

    def test_eo_flag_is_a_sublattice_index(self):
        # ``eo`` is a bitmask of expansion directions in qlat, not an even/odd
        # selector, so the contract is only that the geometry reports a
        # non-negative value and that it is the same on every rank (the geometry
        # is a process-wide singleton built from the same session).
        self.assertGreaterEqual(self.geo.eo, 0)
        self.assertEqual(self.geo.eo, self.geo_ref.eo)
