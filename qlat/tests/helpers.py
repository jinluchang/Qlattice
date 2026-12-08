"""
Helpers shared by the :mod:`qlat` ``unittest`` test modules.\n
The suite is deliberately small and deterministic: every lattice is tiny
(``TOTAL_SITE`` is two sites per direction, i.e. 16 sites), every random object
is derived from a fixed seed constant, and no test reads the wall clock, the
network, ``sys.argv`` or the environment for a decision.  That keeps a full run
in seconds and makes the result reproducible across machines and rank counts.\n
This module is not a test module (its name does not start with ``test_``), so
discovery imports it for the tests instead of collecting it.\n
``qlat_ref`` is a check-time dependency
---------------------------------------
:mod:`qlat_ref` is the pure-NumPy reference implementation the parity tests
cross-check against, so it is the strongest check the suite can make.  It is
however never a runtime dependency of ``qlat`` and may legitimately be absent
(a bare ``pip install qlat`` does not pull it in), so it is imported through the
soft gate below: ``HAS_REF`` is ``False`` and the classes that need it skip with
a one-line reason instead of failing collection.\n
Rank-agnostic comparisons
-------------------------
Most of the suite runs at one rank, but ``mpiexec -n 2`` must work too, so the
numerical helpers never assume that a field's local array covers the whole
lattice:\n
- :func:`gather_field_array` reassembles the *global* ``(multiplicity, Lx, Ly,
Lz, Lt, nc, nc)`` array that :func:`qlat_ref.field.get_array_from_field`
returns, by scattering each local site slab to its global coordinate and
summing over the ranks with ``q.glb_sum``.  Every rank ends up with the same
full array, so a comparison against the reference needs no rank split at all;\n
- :func:`gather_site_major_array` reshapes the same gather into the site-major
  ``(total_volume, multiplicity, nc, nc)`` layout that ``np.asarray(gf)`` uses,
  which is what a direct field-to-field comparison wants;\n
- genuine scalars (``plaq``, ``link_trace``, the gauge functionals, a
  trajectory's ``delta_h``) are reduced quantities: compare them directly, they
  are identical on every rank already.\n
The two that are *not* global and must be summed before comparison are
``q.gf_hamilton_node`` and ``q.gm_hamilton_node``: qlat's bindings return the
node-local contribution (the C++ ``gf_hamilton`` that sums is not exposed), so
the tests wrap them in ``q.glb_sum(...)``.\n
Collective file I/O
-------------------
``Field.save`` and ``Field.load`` are collective: they communicate over
``q.get_comm()``, so a save on rank 0 alone deadlocks the run.  Use
:func:`collective_tmp_path` to agree on one directory on all ranks and call
``save``/``load`` on every rank.
"""

import os
import shutil
import tempfile

import numpy as np
import qlat_utils as qu

import qlat as q

try:
    import qlat_ref as qr
    from qlat_ref import field as qr_field

    HAS_REF = True
    NO_REF_REASON = "qlat_ref is not importable (it is a check-time dependency)"
except Exception as exc:  # noqa: BLE001 - any import failure means "no qlat_ref"
    qr = None
    qr_field = None
    HAS_REF = False
    NO_REF_REASON = f"qlat_ref is not importable ({exc})"

### -------------------------------------------------------------------

#: Lattice of the test suite, at one rank.  Two sites per direction is the
#: smallest lattice that exposes every finite-size path the tests exercise (the
#: rectangle term of the gauge action needs two links in one direction).
TOTAL_SITE = (2, 2, 2, 2)

#: Sites per node direction of the distributed lattice built by
#: :func:`get_total_site`.  Two is again the minimum the rectangle term needs, so
#: the gauge-action test is meaningful at every rank count.
NODE_SITE = 2

#: Fixed seed for every deterministic random object of the suite.
SEED = "qlat-parity-seed"

#: Absolute tolerance of the numerical checks.  Both sides are IEEE-754 doubles
#: computing the same expression in a different order (and, for the reference
#: package, in pure NumPy instead of C++), so agreement is normally near
#: machine epsilon; the tolerance allows a different summation order.
EPS = 1e-13

#: Looser tolerance for the checks that amplify rounding, such as a whole HMC
#: trajectory's ``delta_h`` (an O(100) value here, so this is ~1e-11 relative).
TRAJECTORY_EPS = 1e-9

#: Directory holding ``qlat/`` (two levels above this file).
PACKAGE_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: Directory holding the ``qlat`` package sources.
SOURCE_PACKAGE_DIR = os.path.join(PACKAGE_ROOT, "qlat")

#: Directory holding ``qlat-ref/`` (the sibling package of the monorepo).
REPO_ROOT = os.path.dirname(PACKAGE_ROOT)

### -------------------------------------------------------------------

def get_total_site():
    """Return the lattice used in this run, as a ``tuple`` of four ints.\n
    The suite must pass at any rank count, and ``q.Geometry`` rejects a lattice
    whose extent is not divisible by the node decomposition that the MPI layer
    picked (``q.mpi_utils.default_size_node_list``): at three ranks that
    decomposition is ``1x1x1x3``, so a ``2x2x2x2`` lattice is not decomposable at
    all and ``Geometry`` aborts.\n
    The lattice is therefore derived from the decomposition actually in use:
    every direction gets :data:`NODE_SITE` sites *per node*, and at one rank it
    is exactly :data:`TOTAL_SITE`.  That keeps the lattice as small as it can be
    while every test remains meaningful -- in particular each node still owns at
    least two sites per direction, which the rectangle term of the gauge action
    needs.\n
    Must be called after ``begin_mpi_once()``, because it reads the
    decomposition that ``begin_with_mpi`` established.
    """
    num_node = q.get_num_node()
    if num_node <= 1:
        return tuple(TOTAL_SITE)
    return tuple(int(extent) * NODE_SITE for extent in q.get_size_node().to_list())

def get_size_node():
    """Return the ``size_node`` decomposition ``qlat`` selected for this run."""
    return tuple(q.get_size_node().to_list())

def get_max_difference(left, right):
    """Return the max absolute difference of two arrays, or ``inf`` when empty.\n
    An empty pair (an empty geometry) has nothing to compare and is reported as
    ``0.0``; a shape mismatch is a difference, so it returns ``inf`` rather than
    letting NumPy broadcast silently.
    """
    left = np.asarray(left)
    right = np.asarray(right)
    if left.shape != right.shape:
        return float("inf")
    if left.size == 0:
        return 0.0
    return float(np.max(np.abs(left - right)))

### -------------------------------------------------------------------

def get_geometry(total_site=None):
    """Return a ``q.Geometry`` and the matching ``qr.Geometry``.\n
    Without an explicit ``total_site`` the rank-aware lattice of
    :func:`get_total_site` is used, so the pair is consistent with the MPI
    decomposition in both packages.
    """
    total_site = get_total_site() if total_site is None else tuple(total_site)
    geo = q.Geometry(qu.Coordinate(list(total_site)))
    geo_ref = qr.Geometry(qr.Coordinate(total_site))
    return geo, geo_ref

### -------------------------------------------------------------------

def to_global_array(local_array, geo):
    """Scatter a field's local array into the global lattice array.\n
    ``local_array`` is ``(local_volume, multiplicity, nc, nc)`` (the C-contiguous
    layout ``np.asarray(field)`` returns).  The result is
    ``(multiplicity, Lx, Ly, Lz, Lt, nc, nc)`` filled only for the sites this
    rank owns; the rest stays zero, so the caller must sum over the ranks (see
    :func:`gather_field_array`).\n
    The site order is *not* assumed: each local index is mapped through
    ``geo.g_coordinate_from_index``, which is the one mapping the geometry
    guarantees.
    """
    local_array = np.asarray(local_array)
    total_site = tuple(geo.total_site.to_list())
    multiplicity = local_array.shape[1]
    n_color = local_array.shape[-1]
    out = np.zeros(
        (multiplicity,) + total_site + (n_color, n_color), dtype=local_array.dtype
    )
    for index in range(local_array.shape[0]):
        coordinate = tuple(geo.g_coordinate_from_index(index).to_list())
        out[(slice(None),) + coordinate] = local_array[index]
    return out

def gather_field_array(field):
    """Return the global ``(mult, Lx, Ly, Lz, Lt, nc, nc)`` array of ``field``.\n
    Collective: every rank must call it.  ``q.glb_sum`` leaves all ranks with
    the fully assembled array, so a test can compare it against
    ``qlat_ref.field.get_array_from_field`` without any rank split.
    """
    return np.asarray(q.glb_sum(to_global_array(np.asarray(field), field.geo)))

def gather_site_major_array(field):
    """Return ``field`` as a global site-major ``(volume, mult, nc, nc)`` array.\n
    This is the layout of ``np.asarray(field)``, extended to the whole lattice,
    so it can be compared to ``np.asarray(ref_field)`` (which is always global
    for the reference package).\n
    The dense site index is *Fortran*-ordered over the lattice coordinates --
    component 0 varies fastest, i.e. ``index = x + Lx*(y + Ly*(z + Lz*t))`` --
    so the transposition below is required; a plain ``moveaxis`` + C-order
    ``reshape`` silently permutes the sites and produces a large, wrong
    difference.
    """
    gathered = gather_field_array(field)
    multiplicity = gathered.shape[0]
    n_color = gathered.shape[-1]
    volume = int(np.prod(gathered.shape[1:-2]))
    # (mult, x, y, z, t, nc, nc) -> (t, z, y, x, mult, nc, nc) -> C flatten.
    site_major = np.transpose(gathered, (4, 3, 2, 1, 0, 5, 6))
    return site_major.reshape((volume, multiplicity, n_color, n_color))

def get_global_hamilton_node(gf, ga):
    """Return the *global* gauge-action value of ``gf`` for ``ga``.\n
    ``q.gf_hamilton_node`` is node-local, so the contributions are summed over
    the ranks.  Every rank gets the same number.  The rectangle term
    (``c1 != 0``) needs next-nearest-neighbour links, which the expanded
    geometry cannot provide when a direction has a single site on the node, so
    that combination is only meaningful where each node owns at least two sites
    per direction; the tests that use it check the lattice first.
    """
    return float(q.glb_sum(q.gf_hamilton_node(gf, ga)))

def get_global_momentum_hamilton_node(gm):
    """Return the *global* momentum Hamiltonian of ``gm`` (node-local summed)."""
    return float(q.glb_sum(q.gm_hamilton_node(gm)))

### -------------------------------------------------------------------

def begin_mpi_once():
    """Start MPI for the process, at most once.\n
    ``q.begin_with_mpi`` may be called only once per process: a
    ``begin -> end -> begin`` cycle aborts in the C++ layer, so there is
    deliberately no ``end_with_mpi`` anywhere in the suite.  The guard makes a
    second call a no-op, which is what lets several modules and a pytest worker
    share one interpreter.  Returns ``True`` when MPI is initialised.
    """
    if q.is_initialized():
        return True
    q.begin_with_mpi([[1, 1, 1, 1]])
    return q.is_initialized()

### -------------------------------------------------------------------

def collective_tmp_dir():
    """Create a temporary directory owned by rank 0 and return it on all ranks.\n
    A ``Field.save``/``Field.load`` is collective, so the ranks must agree on
    the path; only rank 0 may create it.  The returned path is a ``str`` on
    every rank.  Remove it with :func:`remove_tmp_dir`.
    """
    path = tempfile.mkdtemp(prefix="qlat-tests-") if q.get_id_node() == 0 else None
    return q.get_comm().bcast(path, root=0)

def remove_tmp_dir(path):
    """Remove a directory made by :func:`collective_tmp_dir` on rank 0."""
    if q.get_id_node() != 0:
        return
    shutil.rmtree(path, ignore_errors=True)

def collective_tmp_path(name):
    """Return ``(directory, path)`` for the collective file ``name``.\n
    Convenience wrapper around :func:`collective_tmp_dir` for the common
    single-file case.
    """
    directory = collective_tmp_dir()
    return directory, os.path.join(directory, name)

### -------------------------------------------------------------------
