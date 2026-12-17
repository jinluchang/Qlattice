"""
Helpers shared by the :mod:`qlat_utils` ``unittest`` test modules.\n
The suite is deliberately small and deterministic: every lattice is tiny
(``TOTAL_SITE`` is four sites per direction, i.e. 16 sites), every random object
is derived from a fixed seed constant, and no test reads the wall clock, the
network, ``sys.argv`` or the environment for a decision.  That keeps a full run
in a few seconds and makes the result reproducible across machines.\n
This module is not a test module (its name does not start with ``test_``), so
discovery imports it for the tests instead of collecting it.\n
``qlat_ref`` is a **test-only** dependency
-------------------------------------------
:mod:`qlat_ref` is the pure-NumPy reference implementation of the same lattice
types and RNG, so comparing against it is the strongest check the suite can make.
It is however never a runtime dependency of ``qlat-utils`` and may legitimately
be absent (a bare ``pip install qlat-utils`` does not pull it in), so it is
imported through the soft gate below: ``HAS_REF`` is ``False`` and the classes
that need it skip with a one-line reason instead of failing collection.\n
The only third-party module the suite may assume
------------------------------------------------
``numpy`` is the only third-party module the suite may assume, because it is a
real runtime dependency of ``qlat-utils``; everything else the suite imports is
either the standard library or the ``qlat_ref`` test-only dependency gated
above.\n
``qlat`` is NEVER imported here
-------------------------------
``qlat`` depends on ``qlat_utils``; importing it from this suite would create a
build cycle (and the nix check of ``qlat-utils`` must not need ``qlat`` at all).
``qlat_grid``/``qlat_cps``/``qlat_gpt`` are out for the same reason.
"""

import os
import unittest

import numpy as np
import qlat_utils as qu

try:
    import qlat_ref as qr

    HAS_REF = True
    _NO_REF_REASON = "qlat_ref is not importable (test-only dependency)"
except Exception as exc:  # noqa: BLE001 - any import failure means "no qlat_ref"
    qr = None
    HAS_REF = False
    _NO_REF_REASON = f"qlat_ref is not importable ({exc})"

### -------------------------------------------------------------------

#: Lattice of the test suite.  Small enough to keep the run in seconds.
TOTAL_SITE = (2, 2, 2, 2)

#: Fixed seed for every deterministic random object of the suite.
SEED = 20240517

#: Absolute/relative tolerance of the numerical checks.
EPS = 1e-10

#: Relative tolerance used when comparing a ``qlat_utils`` value to ``qlat_ref``.
#: Both sides are IEEE-754 doubles computing the same expression, so agreement is
#: normally bit-exact; the tolerance exists to allow a different evaluation order.
REF_EPS = 1e-13

#: Directory holding ``qlat-utils/`` (two levels above this file).
PACKAGE_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: Directory holding the ``qlat_utils`` package sources.
PACKAGE_DIR = os.path.join(PACKAGE_ROOT, "qlat_utils")

#: Whether the interpreter is running with assertions enabled (i.e. not ``-O``).
#: A handful of older ``qlat_utils`` entry points still validate their inputs
#: with bare ``assert`` statements (``Coordinate`` length, ``show_val``,
#: ``merge_jk_idx``, ``get_chunk_list``, ``c_rel_mod``), so their rejection
#: contract only holds when assertions are compiled in.  No test in this suite
#: skips under ``python -O``: the tests that pin such a contract branch on this
#: flag and assert the actual (unvalidated) ``-O`` behaviour, so a future change
#: to the library or to ``-O`` semantics is caught instead of hidden behind a
#: skip.  The new single-class ``LatData`` API validates with explicit
#: exceptions, so its tests run identically in both modes.
DEBUG_ASSERTS = __debug__

#: Historical reason text (kept for reference by the explicit ``-O`` branches).
NO_DEBUG_REASON = (
    "qlat_utils validates this argument with a bare assert, which python -O"
    " strips; run without -O to check the rejection contract"
)

### -------------------------------------------------------------------

def get_max_difference(a, b):
    """Return ``max |a - b|`` over all entries of two equally shaped arrays.\n
    Used where a *scalar* bound is the useful assertion (``assertLessEqual`` on
    a tolerance) rather than an element-wise ``assert_allclose``.  ``a`` and
    ``b`` are converted with ``np.asarray``, so lists, sequences and NumPy
    arrays are all accepted; the result is a Python ``float`` so it prints
    readably on failure.
    """
    a_arr = np.asarray(a)
    b_arr = np.asarray(b)
    if a_arr.shape != b_arr.shape:
        raise AssertionError(f"shape mismatch: {a_arr.shape} != {b_arr.shape}")
    if a_arr.size == 0:
        return 0.0
    return float(np.max(np.abs(a_arr - b_arr)))

def get_relative_difference(a, b):
    """Return ``max |a - b| / max(1, |b|)`` of two arrays as a float."""
    a_arr = np.asarray(a, dtype=np.complex128)
    b_arr = np.asarray(b, dtype=np.complex128)
    if a_arr.shape != b_arr.shape:
        raise AssertionError(f"shape mismatch: {a_arr.shape} != {b_arr.shape}")
    if a_arr.size == 0:
        return 0.0
    scale = max(1.0, float(np.max(np.abs(b_arr))))
    return float(np.max(np.abs(a_arr - b_arr))) / scale

def get_test_lat_data(
    dim_sizes=(2, 3), dim_names=("t", "p"), dtype=qu.DataType.ComplexD
):
    """Return a small :class:`qlat_utils.LatData` with a deterministic value.\n
    The entries are ``arange`` reshaped into ``dim_sizes``, so every index holds
    a distinct, easily predicted value and the buffer round trips can be checked
    exactly instead of statistically.  ``dtype`` is a ``q.DataType`` value and
    defaults to ``DataType.ComplexD``; pass any of the six values to exercise
    the other storage families with the same deterministic values.
    """
    info_list = [[dim_names[dim], dim_sizes[dim]] for dim in range(len(dim_sizes))]
    ld = qu.mk_lat_data(info_list, dtype=dtype)
    value = np.arange(int(np.prod(dim_sizes)), dtype=np.float64).astype(
        ld.dtype.to_numpy()
    )
    ld.from_numpy(value.reshape(dim_sizes))
    return ld

def get_test_array(shape=(4, 5), seed=SEED):
    """Return a deterministic complex ``np.ndarray`` of ``shape``."""
    rng = np.random.default_rng(seed)
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

### -------------------------------------------------------------------

class QlatUtilsTestCase(unittest.TestCase):
    """Base class with the invariants every ``qlat_utils`` run satisfies.\n
    ``qlat_utils`` is used in single-process mode here (no ``mpi4py``), so the
    node identity is the documented single-rank case: node ``0`` of ``1``.  The
    helpers below make that explicit in the tests instead of repeating the
    constants, and :meth:`assert_installed_package` pins the import contract of
    ``tests/_path_guard.py`` from the *inside* of a test module.
    """

    def assert_single_node(self):
        """Assert the single-rank node identity of the test process."""
        self.assertEqual(qu.get_id_node(), 0)
        self.assertEqual(qu.get_num_node(), 1)

    def assert_installed_package(self):
        """Assert that ``qlat_utils`` came from an importable (installed) tree.\n
        A working import is the real contract; the library check additionally
        rejects an unbuilt source tree, which is the failure mode the guard
        exists for.  When the package legitimately builds in place the imported
        directory does contain the shared library, so this holds either way.
        """
        filename = getattr(qu, "__file__", None)
        self.assertIsNotNone(filename, "qlat_utils has no __file__")
        package_dir = os.path.dirname(os.path.abspath(filename))
        self.assertTrue(os.path.isfile(os.path.join(package_dir, "__init__.py")))
        has_lib = any(
            os.path.isfile(os.path.join(package_dir, "lib", name))
            for name in (
                "libqlat-utils.so",
                "libqlat-utils.dylib",
            )
        )
        self.assertTrue(
            has_lib,
            f"qlat_utils was imported from the unbuilt source tree {package_dir}",
        )

    def assert_close_arrays(self, got, want, eps=EPS, msg=""):
        """Assert two arrays agree within ``eps`` (absolute and relative).\n
        Used for the numerical contracts where the exact bit pattern is not the
        promise (a matrix product, an interpolation); the exact-equality checks
        use ``assertEqual``/``np.testing.assert_array_equal`` instead.
        """
        np.testing.assert_allclose(
            np.asarray(got),
            np.asarray(want),
            rtol=eps,
            atol=eps,
            err_msg=msg,
        )
