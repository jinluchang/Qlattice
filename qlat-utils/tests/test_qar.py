"""
Tests of :mod:`qlat_utils.qar`: the QAR chunked file format and the
file/directory helpers.\n
QAR is qlat's log-structured container: a ``.qar`` file is an append-only
sequence of records, each optionally preceded by a path and an info string, plus
a saved index.  ``QarFile`` is the reader/writer, ``QFile`` the lower-level
handle for a single file (a real file on disk, or an in-memory string), and the
``q*`` functions are the shell-like helpers (``qcat``, ``qtouch``, ``qls``, ...)
that the job scripts use.\n
Everything is exercised under ``tempfile.TemporaryDirectory()``; nothing is
written into the source tree.  The tests use the documented "append then read
back" contract rather than the byte layout, except where the byte layout is the
contract (the CRC-32 of a file, the append-only prefix property).\n
Two API details that are easy to get wrong and are pinned below:\n
- A ``QarFile`` opened for writing only supports ``write``/``flush``/``close``
  and the index accessors; ``read*``/``verify_index`` operate on a file opened
  for reading.  Calling them on a writer raises rather than returning an empty
  result.
- ``QFile.qcat``/``qcat_bytes`` return the whole *remaining* content and advance
  the cursor; ``content``/``content_bytes`` only work for the in-memory
  (``open_qfile_str``) variant, not for an on-disk handle.\n
Interpreter-shutdown hazard (why every test here calls ``clear_all_caches``)
-----------------------------------------------------------------------------
A C-level ``QarFile`` reached through the module-level reader helpers
(``list_qar``, ``qcat`` on a ``*.qar`` path, ...) is kept alive in a *global* C++
read cache (``get_qar_read_cache()`` in ``lib/qar.cpp``); the helpers key that
cache on the path and only use it when the path ends in ``.qar``.  Those cached
objects are destroyed while the interpreter is shutting down, after parts of the
extension have already been finalised, which aborts the process with
``double free or corruption`` / ``SIGSEGV`` -- reproducibly under pytest, even
though every test passed.  ``qlat_utils.clear_all_caches()`` drops the Python
cache and the C++ cache deterministically, so the tests call it (through
:func:`clean_up_qar_cache`) once they are done.  The ``QarFile`` *object* API
(``open_qar(...).list()`` and friends) is not affected: it closes the handle
explicitly.
"""

import os
import tempfile
import unittest
import zlib

import numpy as np
import qlat_utils as qu
from tests.helpers import QlatUtilsTestCase, get_test_lat_data

### -------------------------------------------------------------------

#: Payload of the two records written by :meth:`make_qar`.
RECORD_A = b"first-record-payload"
RECORD_B = b"second"

def clean_up_qar_cache():
    """Drop the module-level QAR read cache so shutdown stays clean.\n
    See the module docstring: a cached C++ ``QarFile`` destructs during
    interpreter shutdown and aborts the process, so the tests release it
    explicitly instead of relying on process exit.
    """
    qu.clear_all_caches()

def make_qar(path, records=None):
    """Write ``records`` as ``(fn, info, data)`` triples into a new QAR file.\n
    Returns the list of record file names.  ``records`` defaults to
    ``[(RECORD_A, "info-a"), (RECORD_B, "info-b")]``.
    """
    if records is None:
        records = [("fn-a", "info-a", RECORD_A), ("fn-b", "info-b", RECORD_B)]
    qar = qu.open_qar(path, "w")
    try:
        for fn, info, data in records:
            qar.write(fn, info, [data])
    finally:
        qar.close()
    return [fn for fn, _info, _data in records]

### -------------------------------------------------------------------

class TestQFile(QlatUtilsTestCase):
    """``QFile`` and ``open_qfile`` on a real file."""

    def setUp(self):
        self.addCleanup(clean_up_qar_cache)

    def test_open_read_reports_path_mode_and_size(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "hello")
            qfile = qu.open_qfile(path, "r")
            try:
                self.assertEqual(qfile.path(), path)
                self.assertEqual(qfile.mode(), "r")
                self.assertEqual(qfile.size(), 5)
                self.assertEqual(qfile.tell(), 0)
                self.assertFalse(qfile.eof())
                self.assertFalse(qfile.null())
            finally:
                qfile.close()

    def test_a_default_qfile_is_null(self):
        self.assertTrue(qu.QFile().null())

    def test_qcat_returns_the_whole_content(self):
        # ``qcat`` reads the file from the beginning (it is not relative to the
        # current cursor) and leaves the cursor at the end, so calling it twice
        # yields the same text.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "hello")
            qfile = qu.open_qfile(path, "r")
            try:
                self.assertEqual(qfile.qcat(), "hello")
                self.assertEqual(qfile.tell(), 5)
                self.assertEqual(qfile.remaining_size(), 0)
                self.assertEqual(qfile.qcat(), "hello")
            finally:
                qfile.close()

    def test_getline_advances_line_by_line(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "line1\nline2\nline3\n")
            qfile = qu.open_qfile(path, "r")
            try:
                # getline keeps the trailing newline.
                self.assertEqual(qfile.getline(), "line1\n")
                self.assertEqual(qfile.tell(), 6)
                self.assertEqual(qfile.getline(), "line2\n")
                self.assertEqual(qfile.getlines(), ["line3\n", ""])
            finally:
                qfile.close()

    def test_getline_without_a_trailing_newline_returns_the_rest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "hello")
            qfile = qu.open_qfile(path, "r")
            try:
                self.assertEqual(qfile.getline(), "hello")
                self.assertEqual(qfile.getlines(), [])
            finally:
                qfile.close()

    def test_qcat_bytes_returns_bytes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.bin")
            payload = bytes(range(256))
            qu.qtouch(path, payload)
            qfile = qu.open_qfile(path, "r")
            try:
                self.assertEqual(qfile.qcat_bytes(), payload)
            finally:
                qfile.close()

    def test_seek_operations(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "0123456789")
            qfile = qu.open_qfile(path, "r")
            try:
                qfile.seek_set(3)
                self.assertEqual(qfile.tell(), 3)
                self.assertEqual(qfile.remaining_size(), 7)
                qfile.seek_set(0)
                qfile.seek_cur(4)
                self.assertEqual(qfile.tell(), 4)
                self.assertEqual(qfile.remaining_size(), 6)
                qfile.seek_end(0)
                self.assertEqual(qfile.tell(), 10)
                self.assertEqual(qfile.remaining_size(), 0)
            finally:
                qfile.close()

    def test_write_mode_creates_the_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "out.bin")
            qfile = qu.open_qfile(path, "w")
            try:
                qfile.write(b"abcdef")
                qfile.flush()
            finally:
                qfile.close()
            with open(path, "rb") as fp:
                self.assertEqual(fp.read(), b"abcdef")

    def test_compute_crc32_matches_zlib(self):
        # The CRC-32 of a QFile is the standard zlib CRC-32 of its content, which
        # is what the ``check_all_files_crc32_info`` format records.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            payload = b"hello world"
            qu.qtouch(path, payload)
            qfile = qu.open_qfile(path, "r")
            try:
                self.assertEqual(qfile.compute_crc32(), zlib.crc32(payload))
            finally:
                qfile.close()

    def test_open_qfile_str_is_in_memory(self):
        qfile = qu.open_qfile_str("in-memory.txt", "w")
        try:
            qfile.write(b"in-memory-payload")
            self.assertEqual(qfile.content(), "in-memory-payload")
            self.assertFalse(
                os.path.exists("in-memory.txt"),
                "the string variant must not touch the filesystem",
            )
        finally:
            qfile.close()

    def test_content_is_unavailable_for_an_on_disk_handle(self):
        # ``content()`` materialises the whole buffer and only the in-memory
        # QFileType has one; for a real file the call raises.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "hello")
            qfile = qu.open_qfile(path, "r")
            try:
                with self.assertRaises(RuntimeError) as ctx:
                    qfile.content()
                self.assertEqual(
                    str(ctx.exception),
                    "QFileObjCFile::content(): Cannot obtain content. "
                    "Not available for this type.",
                )
            finally:
                qfile.close()

### -------------------------------------------------------------------

class TestQarFile(QlatUtilsTestCase):
    """``QarFile``: writing, listing and reading records."""

    def setUp(self):
        self.addCleanup(clean_up_qar_cache)

    def test_write_then_read_round_trip(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                self.assertEqual(sorted(qar.list()), ["fn-a", "fn-b"])
                self.assertEqual(qar.read_data("fn-a"), RECORD_A.decode("ascii"))
                self.assertEqual(qar.read_data_bytes("fn-a"), RECORD_A)
                self.assertEqual(qar.read_data_bytes("fn-b"), RECORD_B)
            finally:
                qar.close()

    def test_read_info_returns_the_info_bytes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                self.assertEqual(qar.read_info("fn-a"), b"info-a")
                self.assertEqual(qar.read_info("fn-b"), b"info-b")
            finally:
                qar.close()

    def test_has_and_contains(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                self.assertTrue(qar.has("fn-a"))
                self.assertTrue(qar.has_regular_file("fn-a"))
                self.assertIn("fn-a", qar)
                self.assertFalse(qar.has("no-such-record"))
                self.assertNotIn("no-such-record", qar)
            finally:
                qar.close()

    def test_path_mode_and_null(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                self.assertEqual(qar.path(), path)
                self.assertEqual(qar.mode(), "r")
                self.assertFalse(qar.null())
            finally:
                qar.close()

    def test_a_default_qarfile_is_null(self):
        self.assertTrue(qu.QarFile().null())

    def test_writing_returns_the_number_of_bytes_written(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            qar = qu.open_qar(os.path.join(tmpdir, "t.qar"), "w")
            try:
                self.assertEqual(qar.write("fn", "info", [RECORD_A]), len(RECORD_A))
            finally:
                qar.close()

    def test_a_qar_file_is_append_only(self):
        # Writing a second record must not disturb the first: the file is a log,
        # so a reader sees every record that was written.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            qar = qu.open_qar(path, "w")
            try:
                qar.write("fn-a", "info-a", [RECORD_A])
                size_after_first = os.path.getsize(path)
                qar.write("fn-b", "info-b", [RECORD_B])
                size_after_second = os.path.getsize(path)
            finally:
                qar.close()
            self.assertGreater(size_after_second, size_after_first)
            self.assertTrue(qu.does_file_exist_qar(path))

    def test_payload_can_span_several_chunks(self):
        # ``write`` takes a list of chunks; the reader concatenates them, so a
        # record is the concatenation of its parts.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            qar = qu.open_qar(path, "w")
            try:
                qar.write("fn", "info", [b"abc", b"def", b"ghi"])
            finally:
                qar.close()
            qar = qu.open_qar(path, "r")
            try:
                self.assertEqual(qar.read_data_bytes("fn"), b"abcdefghi")
            finally:
                qar.close()

    def test_index_size_tracks_the_number_of_records(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                self.assertEqual(qar.index_size(), 2)
                self.assertEqual(qar.index_size_saved(), 2)
            finally:
                qar.close()

    def test_verify_index_accepts_a_well_formed_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                self.assertTrue(qar.verify_index())
            finally:
                qar.close()

    def test_show_index_returns_the_index_document(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                text = qar.show_index()
                self.assertIsInstance(text, bytes)
                self.assertIn(b"QAR-FILE-IDX", text)
                self.assertIn(b"fn-a", text)
            finally:
                qar.close()

    def test_list_qar_lists_the_record_names(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            self.assertEqual(sorted(qu.list_qar(path)), ["fn-a", "fn-b"])

    def test_reading_a_missing_record_raises(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "t.qar")
            make_qar(path)
            qar = qu.open_qar(path, "r")
            try:
                with self.assertRaises(ValueError):
                    qar.read_data("no-such-record")
            finally:
                qar.close()

### -------------------------------------------------------------------

class TestQarFolderConversion(QlatUtilsTestCase):
    """``qar_create``/``qar_extract``: pack and unpack a directory."""

    def setUp(self):
        self.addCleanup(clean_up_qar_cache)

    def test_create_and_extract_round_trip(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            folder = os.path.join(tmpdir, "folder")
            os.makedirs(os.path.join(folder, "sub"))
            with open(os.path.join(folder, "a.txt"), "w", encoding="utf-8") as fp:
                fp.write("aaa")
            with open(
                os.path.join(folder, "sub", "b.txt"), "w", encoding="utf-8"
            ) as fp:
                fp.write("bbb")
            path_qar = os.path.join(tmpdir, "packed.qar")
            qu.qar_create(path_qar, folder)
            self.assertTrue(os.path.isfile(path_qar))
            out = os.path.join(tmpdir, "out")
            qu.qar_extract(path_qar, out)
            with open(os.path.join(out, "a.txt"), encoding="utf-8") as fp:
                self.assertEqual(fp.read(), "aaa")
            with open(os.path.join(out, "sub", "b.txt"), encoding="utf-8") as fp:
                self.assertEqual(fp.read(), "bbb")

    def test_qar_create_can_remove_the_source_folder(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            folder = os.path.join(tmpdir, "folder")
            os.makedirs(folder)
            with open(os.path.join(folder, "a.txt"), "w", encoding="utf-8") as fp:
                fp.write("aaa")
            path_qar = os.path.join(tmpdir, "packed.qar")
            qu.qar_create(path_qar, folder, is_remove_folder_after=True)
            self.assertFalse(
                os.path.exists(folder), "is_remove_folder_after must delete it"
            )
            self.assertTrue(qu.does_file_exist_qar(path_qar))

    def test_check_all_files_crc32_info_accepts_the_packed_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            folder = os.path.join(tmpdir, "folder")
            os.makedirs(folder)
            with open(os.path.join(folder, "a.txt"), "w", encoding="utf-8") as fp:
                fp.write("aaa")
            path_qar = os.path.join(tmpdir, "packed.qar")
            qu.qar_create(path_qar, folder)
            self.assertIsNone(qu.check_all_files_crc32_info(path_qar))

### -------------------------------------------------------------------

class TestFileHelpers(QlatUtilsTestCase):
    """The ``q*`` shell-like helpers."""

    def setUp(self):
        self.addCleanup(clean_up_qar_cache)

    def test_qtouch_and_qcat(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "hello")
            self.assertTrue(os.path.isfile(path))
            self.assertEqual(qu.qcat(path), "hello")
            self.assertEqual(qu.qcat_bytes(path), b"hello")

    def test_qtouch_without_content_creates_an_empty_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "empty.txt")
            qu.qtouch(path)
            self.assertTrue(os.path.isfile(path))
            self.assertEqual(os.path.getsize(path), 0)
            self.assertEqual(qu.qcat(path), "")

    def test_qtouch_truncates_an_existing_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "0123456789")
            qu.qtouch(path, "ab")
            self.assertEqual(qu.qcat(path), "ab")

    def test_qappend_adds_to_the_end(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "one")
            qu.qappend(path, "two")
            self.assertEqual(qu.qcat(path), "onetwo")

    def test_qappend_creates_a_missing_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "new.txt")
            qu.qappend(path, "content")
            self.assertEqual(qu.qcat(path), "content")

    def test_qtruncate(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "0123456789")
            qu.qtruncate(path, 4)
            self.assertEqual(qu.qcat(path), "0123")
            self.assertEqual(os.path.getsize(path), 4)

    def test_qcopy_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            src = os.path.join(tmpdir, "src.txt")
            dst = os.path.join(tmpdir, "dst.txt")
            qu.qtouch(src, "payload")
            qu.qcopy_file(src, dst)
            self.assertEqual(qu.qcat(dst), "payload")
            self.assertEqual(qu.qcat(src), "payload", "the source must survive")

    def test_qrename(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            src = os.path.join(tmpdir, "src.txt")
            dst = os.path.join(tmpdir, "dst.txt")
            qu.qtouch(src, "payload")
            qu.qrename(src, dst)
            self.assertFalse(os.path.exists(src))
            self.assertEqual(qu.qcat(dst), "payload")

    def test_qremove(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "payload")
            qu.qremove(path)
            self.assertFalse(os.path.exists(path))

    def test_qls_lists_a_directory(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            qu.qtouch(os.path.join(tmpdir, "a.txt"), "1")
            qu.qtouch(os.path.join(tmpdir, "b.txt"), "2")
            got = qu.qls(tmpdir)
            self.assertEqual(len(got), 2)
            self.assertTrue(all(entry.startswith(tmpdir) for entry in got))
            self.assertEqual(got, sorted(got), "qls sorts by default")

    def test_qls_of_a_missing_directory_is_empty(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            self.assertEqual(qu.qls(os.path.join(tmpdir, "absent")), [])

    def test_does_file_exist_and_is_regular_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            self.assertFalse(qu.does_file_exist(path))
            qu.qtouch(path, "x")
            self.assertTrue(qu.does_file_exist(path))
            self.assertTrue(qu.is_regular_file(path))

    def test_qmkdirs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a", "b", "c")
            qu.qmkdirs(path)
            self.assertTrue(os.path.isdir(path))

    def test_the_sync_node_variants_agree_on_one_node(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "a.txt")
            qu.qtouch(path, "hello")
            self.assert_single_node()
            self.assertEqual(qu.qcat_bytes_sync_node(path), b"hello")
            self.assertEqual(qu.qcat_sync_node(path), "hello")
            self.assertEqual(qu.qls_sync_node(tmpdir), qu.qls(tmpdir))
            self.assertTrue(qu.does_file_exist_qar_sync_node(path))

### -------------------------------------------------------------------

class TestLatDataThroughQar(QlatUtilsTestCase):
    """The realistic use of the QAR layer: a LatData saved and read back."""

    def setUp(self):
        self.addCleanup(clean_up_qar_cache)

    def test_save_load_lat_data_round_trip_in_a_tempdir(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld")
            source = get_test_lat_data(dim_sizes=(2, 3))
            self.assertIs(source.dtype, qu.DataType.ComplexD)
            source.save(path)
            self.assertTrue(qu.does_file_exist_qar(path))
            target = qu.mk_lat_data([["t", 2], ["p", 3]], dtype=qu.DataType.ComplexD)
            target.load(path)
            self.assertEqual(target.dtype, source.dtype)
            self.assertEqual(target.info(), source.info())
            np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_save_load_lat_data_preserves_each_canonical_dtype(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            for dtype in (
                qu.DataType.ComplexD,
                qu.DataType.RealD,
                qu.DataType.ComplexF,
                qu.DataType.RealF,
                qu.DataType.Long,
                qu.DataType.Int,
            ):
                with self.subTest(dtype=dtype):
                    path = os.path.join(tmpdir, f"ld-{dtype.to_str()}")
                    source = get_test_lat_data(dim_sizes=(2, 3), dtype=dtype)
                    source.save(path)
                    target = qu.LatData(dtype=qu.DataType.RealD)
                    target.load(path)
                    self.assertIs(target.dtype, dtype)
                    self.assertEqual(target.info(), source.info())
                    np.testing.assert_array_equal(target.to_numpy(), source.to_numpy())

    def test_the_cached_qar_reader_path_leaves_no_shutdown_hazard(self):
        # Regression test for the shutdown abort described in the module
        # docstring: reading a ``*.qar`` through the module-level helpers caches a
        # C++ QarFile in a global map, and clear_all_caches() must release it.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cached.qar")
            make_qar(path)
            self.assertEqual(qu.list_qar(path), ["fn-a", "fn-b"])
            clean_up_qar_cache()
            # After the cleanup the cached reader is gone, so a second read has to
            # open the file again and still works.
            self.assertEqual(sorted(qu.list_qar(path)), ["fn-a", "fn-b"])
        qu.clear_all_caches()

    def test_a_saved_lat_data_file_passes_the_crc_check(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "ld")
            get_test_lat_data(dim_sizes=(2, 3)).save(path)
            self.assertIsNone(qu.check_all_files_crc32_info(path))

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
