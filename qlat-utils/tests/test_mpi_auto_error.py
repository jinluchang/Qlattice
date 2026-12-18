"""Python-side checks for the generic MPI error-agreement helper.\n
The qlat-utils suite runs single-rank (no MPI); the multi-rank selection
semantics are exercised by ``qlat/tests/test_mpi.py``.
"""

import unittest

import qlat_utils as qu

### -------------------------------------------------------------------

class TestMpiAutoError(unittest.TestCase):
    """Single-rank fast path and exact string contract."""

    def test_empty_input_is_no_error(self):
        self.assertEqual(qu.mpi_auto_error(), "")
        self.assertEqual(qu.mpi_auto_error(""), "")
        self.assertEqual(qu.mpi_auto_error("", priority=123), "")
        self.assertEqual(qu.mpi_auto_error(local_error=""), "")

    def test_single_rank_returns_exact_message(self):
        for error in (
            "ValueError: bad root",
            "TypeError: path must be a str",
            "BufferError: target has a live view",
            "RuntimeError: ",
            "ValueError: colon:inside\nsecond line\t中文",
        ):
            with self.subTest(error=error):
                self.assertEqual(qu.mpi_auto_error(error), error)
                self.assertEqual(qu.mpi_auto_error(error, priority=-7), error)
                self.assertEqual(qu.mpi_auto_error(error, priority=99), error)

    def test_single_rank_long_message(self):
        long_error = "ValueError: " + "long-error-" * 100000
        self.assertEqual(qu.mpi_auto_error(long_error), long_error)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
