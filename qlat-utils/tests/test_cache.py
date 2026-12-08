"""
Tests of the two caching layers: :mod:`qlat_utils.lru_cache` (``LRUCache``) and
the ``cache_call`` decorator in :mod:`qlat_utils.utils_io`.  The hierarchical
``qlat_utils.cache`` module (``mk_cache``/``rm_cache``/``clean_cache``) is
covered here as well, since the three are one subsystem.\n
``LRUCache`` is a fixed-capacity ``OrderedDict`` with least-recently-used
eviction; ``cache_call`` is the decorator the analysis scripts wrap expensive
functions with, keying the cache on a SHA-256 of the pickled arguments (so NumPy
arrays and nested containers are valid arguments) and optionally persisting the
results under a directory.  Both are tested through observable behaviour -- what
gets recomputed, what is evicted, what survives on disk -- rather than through
their internals.\n
The persistent form writes ``{path}/data/{key}.pickle`` and
``{path}/info/{key}.json``; the tests use a ``tempfile.TemporaryDirectory()``.
"""

import os
import tempfile
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import QlatUtilsTestCase

### -------------------------------------------------------------------

class TestLRUCache(QlatUtilsTestCase):
    """The ``LRUCache`` container: hit, miss and eviction."""

    def test_construction_sets_the_capacity(self):
        self.assertEqual(qu.LRUCache(4).capacity, 4)
        self.assertEqual(qu.LRUCache(0).capacity, 0)
        self.assertEqual(len(qu.LRUCache(4).cache), 0)

    def test_get_returns_the_default_on_a_miss(self):
        cache = qu.LRUCache(4)
        self.assertIsNone(cache.get("missing"))
        self.assertEqual(cache.get("missing", "fallback"), "fallback")
        self.assertNotIn("missing", cache, "a miss must not be inserted")

    def test_get_returns_the_stored_value_on_a_hit(self):
        cache = qu.LRUCache(4)
        cache["a"] = 1
        self.assertEqual(cache.get("a"), 1)
        self.assertIn("a", cache)

    def test_getitem_and_setitem(self):
        cache = qu.LRUCache(4)
        cache["a"] = 1
        self.assertEqual(cache["a"], 1)
        with self.assertRaises(KeyError):
            cache["missing"]

    def test_setitem_overwrites(self):
        cache = qu.LRUCache(4)
        cache["a"] = 1
        cache["a"] = 2
        self.assertEqual(cache["a"], 2)
        self.assertEqual(len(cache.cache), 1)

    def test_eviction_removes_the_least_recently_used_entry(self):
        cache = qu.LRUCache(2)
        cache["a"] = 1
        cache["b"] = 2
        cache["c"] = 3
        self.assertNotIn("a", cache, "the oldest entry must be evicted")
        self.assertIn("b", cache)
        self.assertIn("c", cache)

    def test_a_read_refreshes_the_recency(self):
        cache = qu.LRUCache(2)
        cache["a"] = 1
        cache["b"] = 2
        _ = cache["a"]
        cache["c"] = 3
        self.assertIn("a", cache, "a read entry must not be evicted next")
        self.assertNotIn("b", cache)

    def test_get_also_refreshes_the_recency(self):
        cache = qu.LRUCache(2)
        cache["a"] = 1
        cache["b"] = 2
        _ = cache.get("a")
        cache["c"] = 3
        self.assertIn("a", cache)
        self.assertNotIn("b", cache)

    def test_a_zero_capacity_cache_stores_nothing(self):
        # ``cache_call(maxsize=0)`` documents this as "the LRUCache is
        # effectively turned off".
        cache = qu.LRUCache(0)
        cache["a"] = 1
        self.assertNotIn("a", cache)
        self.assertEqual(len(cache.cache), 0)

    def test_clear_empties_the_cache(self):
        cache = qu.LRUCache(4)
        cache["a"] = 1
        cache["b"] = 2
        cache.clear()
        self.assertEqual(len(cache.cache), 0)

    def test_none_is_a_valid_stored_value(self):
        cache = qu.LRUCache(2)
        cache["a"] = None
        self.assertIn("a", cache)
        self.assertIsNone(cache.get("a", "fallback"))

### -------------------------------------------------------------------

class TestCacheCall(QlatUtilsTestCase):
    """The in-memory behaviour of the ``cache_call`` decorator."""

    def test_a_repeated_call_is_served_from_the_cache(self):
        calls = []
        #
        @qu.cache_call()
        def square(x):
            calls.append(x)
            return x**2
        #
        self.assertEqual(square(3), 9)
        self.assertEqual(square(3), 9)
        self.assertEqual(calls, [3], "the body must run only once")

    def test_different_arguments_recompute(self):
        calls = []
        #
        @qu.cache_call()
        def square(x):
            calls.append(x)
            return x**2
        #
        self.assertEqual(square(3), 9)
        self.assertEqual(square(4), 16)
        self.assertEqual(calls, [3, 4])

    def test_kwargs_are_part_of_the_key(self):
        calls = []
        #
        @qu.cache_call()
        def power(x, *, exponent=2):
            calls.append((x, exponent))
            return x**exponent
        #
        self.assertEqual(power(2), 4)
        self.assertEqual(power(2, exponent=3), 8)
        self.assertEqual(power(2, exponent=3), 8)
        self.assertEqual(len(calls), 2)

    def test_numpy_arguments_are_hashed_by_value(self):
        calls = []
        #
        @qu.cache_call()
        def total(arr):
            calls.append(1)
            return float(np.sum(arr))
        #
        self.assertEqual(total(np.array([1.0, 2.0])), 3.0)
        self.assertEqual(total(np.array([1.0, 2.0])), 3.0)
        self.assertEqual(len(calls), 1, "an equal array must be a cache hit")
        self.assertEqual(total(np.array([3.0, 4.0])), 7.0)
        self.assertEqual(len(calls), 2)

    def test_structured_arguments_are_hashed(self):
        calls = []
        #
        @qu.cache_call()
        def count(value):
            calls.append(1)
            return len(value)
        #
        self.assertEqual(count({"a": [1, 2, 3]}), 1)
        self.assertEqual(count({"a": [1, 2, 3]}), 1)
        self.assertEqual(len(calls), 1)

    def test_a_no_argument_function_is_cached(self):
        calls = []
        #
        @qu.cache_call()
        def constant():
            calls.append(1)
            return 42
        #
        self.assertEqual(constant(), 42)
        self.assertEqual(constant(), 42)
        self.assertEqual(len(calls), 1)

    def test_clear_forces_a_recompute(self):
        calls = []
        #
        @qu.cache_call()
        def value(x):
            calls.append(x)
            return x
        #
        value(1)
        value.clear()
        value(1)
        self.assertEqual(calls, [1, 1])

    def test_force_recompute_bypasses_the_cache(self):
        calls = []
        #
        @qu.cache_call()
        def value(x):
            calls.append(x)
            return x
        #
        value(1)
        value(1, is_force_recompute=True)
        self.assertEqual(calls, [1, 1])
        # ... and the recomputed result is what gets cached afterwards.
        value(1)
        self.assertEqual(len(calls), 2)

    def test_the_wrapped_function_is_reachable(self):
        def original(x):
            return x + 1
        #
        wrapped = qu.cache_call()(original)
        self.assertIs(wrapped.func, original)
        self.assertIsInstance(wrapped.cache, qu.LRUCache)

    def test_get_state_enters_the_key(self):
        # The documented use: cache on a global analysis setting, so changing it
        # invalidates every entry.
        calls = []
        state = {"block_size": 1}
        #
        @qu.cache_call(get_state=lambda: state["block_size"])
        def value(x):
            calls.append((x, state["block_size"]))
            return x
        #
        value(1)
        state["block_size"] = 2
        value(1)
        self.assertEqual(len(calls), 2, "a new state must be a new cache key")

    def test_is_hash_args_false_keys_on_the_argument_objects(self):
        calls = []
        #
        @qu.cache_call(is_hash_args=False)
        def value(x):
            calls.append(x)
            return x
        #
        value(1)
        value(1)
        self.assertEqual(len(calls), 1)

    def test_a_lru_bound_evicts_old_entries(self):
        calls = []
        #
        @qu.cache_call(maxsize=1)
        def value(x):
            calls.append(x)
            return x
        #
        value(1)
        value(2)
        value(1)
        self.assertEqual(calls, [1, 2, 1], "maxsize=1 cannot hold two entries")

### -------------------------------------------------------------------

class TestCacheCallPersistence(QlatUtilsTestCase):
    """The on-disk ``path=`` form of ``cache_call``."""

    def test_results_are_written_under_data_and_info(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cache")
            #
            @qu.cache_call(maxsize=0, path=path)
            def value(x):
                return {"v": x * 10}
            #
            self.assertEqual(value(2), {"v": 20})
            data_dir = os.path.join(path, "data")
            info_dir = os.path.join(path, "info")
            self.assertTrue(os.path.isdir(data_dir))
            self.assertTrue(os.path.isdir(info_dir))
            self.assertEqual(len(os.listdir(data_dir)), 1)
            self.assertEqual(len(os.listdir(info_dir)), 1)

    def test_a_second_call_in_the_same_process_is_a_hit(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cache")
            calls = []
            #
            @qu.cache_call(maxsize=0, path=path)
            def value(x):
                calls.append(x)
                return x * 2
            #
            self.assertEqual(value(3), 6)
            self.assertEqual(value(3), 6)
            self.assertEqual(calls, [3])

    def test_a_fresh_decorator_reads_the_persisted_result(self):
        # The point of the persistent form: a new process (modelled here by a
        # second decorator over a different body) reuses the saved value instead
        # of recomputing.  The key includes ``func.__qualname__``, so both
        # functions must share a name for the hit to happen -- which is exactly
        # how a re-run of the same script finds its own cache.
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cache")
            calls = []
            #
            def make(body):
                @qu.cache_call(maxsize=0, path=path)
                def value(x):
                    calls.append(body)
                    return body(x)
                #
                return value
            #
            first = make(lambda x: {"v": x * 10})
            self.assertEqual(first(5), {"v": 50})
            calls.clear()
            second = make(lambda x: {"v": -1})
            self.assertEqual(second(5), {"v": 50}, "the saved result must be read")
            self.assertEqual(calls, [], "the body must not run on a disk hit")

    def test_different_arguments_get_different_files(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cache")
            #
            @qu.cache_call(maxsize=0, path=path)
            def value(x):
                return x
            #
            value(1)
            value(2)
            self.assertEqual(len(os.listdir(os.path.join(path, "data"))), 2)

    def test_numpy_results_persist(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = os.path.join(tmpdir, "cache")
            calls = []
            #
            def make(body):
                @qu.cache_call(maxsize=0, path=path)
                def value(x):
                    calls.append(x)
                    return body(x)
                #
                return value
            #
            make(lambda x: np.arange(float(x)))(4)
            calls.clear()
            got = make(lambda x: np.zeros(1))(4)
            np.testing.assert_array_equal(got, np.arange(4.0))
            self.assertEqual(calls, [], "the persisted array must be reused")

### -------------------------------------------------------------------

class TestHierarchicalCache(QlatUtilsTestCase):
    """``mk_cache``/``rm_cache``/``clean_cache`` and the ``cache`` tree."""

    def setUp(self):
        self.addCleanup(qu.clear_all_caches)

    def test_mk_cache_creates_nested_entries(self):
        qu.mk_cache("test-mk-cache", "level2")
        self.assertIn("test-mk-cache", qu.cache)
        self.assertIn("level2", qu.cache["test-mk-cache"])

    def test_mk_cache_returns_the_same_object_on_a_second_call(self):
        first = qu.mk_cache("test-mk-cache-idem")
        second = qu.mk_cache("test-mk-cache-idem")
        self.assertIs(first, second)

    def test_the_cache_records_its_key_path(self):
        node = qu.mk_cache("test-cache-keys", "child")
        self.assertEqual(node.cache_keys, ("test-cache-keys", "child"))

    def test_show_cache_keys_formats_the_path(self):
        self.assertEqual(qu.show_cache_keys(["a", "b"]), "['a']['b']")
        self.assertEqual(qu.show_cache_keys([]), "")

    def test_list_cache_mirrors_the_structure(self):
        qu.mk_cache("test-list-cache")
        listed = qu.list_cache()
        self.assertIn("test-list-cache", listed)

    def test_rm_cache_removes_a_leaf(self):
        qu.mk_cache("test-rm-cache", "child")
        qu.rm_cache("test-rm-cache", "child")
        self.assertNotIn("child", qu.cache["test-rm-cache"])

    def test_rm_cache_of_a_missing_key_is_a_no_op(self):
        qu.mk_cache("test-rm-missing")
        # Neither an absent root nor an absent leaf may raise.
        qu.rm_cache("test-rm-missing", "absent")
        qu.rm_cache("never-created")
        self.assertIn("test-rm-missing", qu.cache)

    def test_clean_cache_keeps_the_structure_and_drops_the_values(self):
        node = qu.mk_cache("test-clean-cache")
        node["payload"] = 1
        self.assertIn("payload", node)
        qu.clean_cache()
        self.assertIn("test-clean-cache", qu.cache, "the structure must survive")
        self.assertNotIn("payload", node, "the values must be dropped")

    def test_clear_all_caches_empties_the_tree(self):
        qu.mk_cache("test-clear-all")
        qu.clear_all_caches()
        self.assertEqual(len(qu.cache), 0)

    def test_get_all_caches_info_is_listable(self):
        qu.mk_cache("test-caches-info")
        info = qu.get_all_caches_info()
        self.assertIsInstance(list(info), list)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
