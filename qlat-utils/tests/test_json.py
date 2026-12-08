"""
Tests of the JSON serialization module (``qlat_utils/json.py``).\n
``qlat_utils`` extends the standard :mod:`json` codec with a tagged-object
convention: a value the standard encoder cannot represent is written as a dict
carrying its payload plus ``"__extended_json_type__": <type name>``, and the
decoder rebuilds the original type from that tag.  The public entry points are
``qlat_utils.json_dumps`` and ``qlat_utils.json_loads``.\n
IMPORTANT, documented deviation
-------------------------------
The module *documentation name* is ``qlat_utils.json``, but
``qlat_utils.json`` as an attribute of the imported package is the **standard
library** ``json`` module, not this one: ``qlat_utils/__init__.py`` does
``from .c import *`` which re-exports everything, and the ``json`` name is
therefore bound to the stdlib module that ``qlat_utils.json`` itself imported.
The names *inside* this module are exported flat (``qlat_utils.json_dumps``,
``qlat_utils.QlatEncoder``, ...), so the tests use those rather than
``qu.json.json_dumps``, which does not exist.  Both facts are pinned below so a
future change to the export structure cannot silently break callers.\n
The file round-trip helpers (``save_bytes``/``load_bytes``,
``save_json_obj``/``load_json_obj``) are :mod:`qlat_utils.utils_io`; the JSON
codec itself is pure (it never touches the filesystem), so persistence is
covered in ``test_utils_io.py`` instead.
"""

import json
import unittest

import numpy as np
import qlat_utils as qu
from tests.helpers import QlatUtilsTestCase

### -------------------------------------------------------------------

#: The tag field that carries the original type name through the JSON text.
TYPE_TAG = "__extended_json_type__"

### -------------------------------------------------------------------

class TestJsonModuleSurface(QlatUtilsTestCase):
    """The names the package actually exports for JSON."""

    def test_codec_functions_are_exported_flat(self):
        self.assertTrue(callable(qu.json_dumps))
        self.assertTrue(callable(qu.json_loads))

    def test_encoder_and_decoder_classes_are_exported(self):
        self.assertTrue(isinstance(qu.QlatEncoder, type))
        self.assertTrue(isinstance(qu.QlatDecoder, type))
        self.assertTrue(issubclass(qu.QlatEncoder, json.JSONEncoder))
        self.assertTrue(issubclass(qu.QlatDecoder, json.JSONDecoder))

    def test_the_json_attribute_is_the_standard_library_module(self):
        # Pinned deliberately: `from .c import *` rebinds `qlat_utils.json` to
        # the stdlib module of the same name, so `qu.json.json_dumps` does not
        # exist and callers must use the flat `qu.json_dumps`.
        self.assertIs(qu.json, json)
        self.assertFalse(hasattr(qu.json, "json_dumps"))

### -------------------------------------------------------------------

class TestJsonScalars(QlatUtilsTestCase):
    """Scalar round trips, including the NumPy scalar types."""

    def test_plain_python_values_round_trip(self):
        for value in (0, 1, -17, 2**62, 0.0, 1.5, -2.25e-300, 1e300):
            with self.subTest(value=value):
                self.assertEqual(qu.json_loads(qu.json_dumps(value)), value)

    def test_bool_and_none_round_trip(self):
        for value in (True, False, None):
            with self.subTest(value=value):
                self.assertEqual(qu.json_loads(qu.json_dumps(value)), value)

    def test_unicode_text_round_trips(self):
        text = "héllo → 世界 \u00e9"
        self.assertEqual(qu.json_loads(qu.json_dumps(text)), text)

    def test_complex_round_trips_as_python_complex(self):
        value = 1.5 - 2.25j
        got = qu.json_loads(qu.json_dumps(value))
        self.assertEqual(got, value)
        self.assertIsInstance(got, complex)

    def test_complex_is_tagged_in_the_text(self):
        text = qu.json_dumps(1 + 2j)
        payload = json.loads(text)
        self.assertEqual(payload[TYPE_TAG], "complex")
        self.assertEqual(payload["real"], 1.0)
        self.assertEqual(payload["imag"], 2.0)

    def test_numpy_complex64_keeps_its_dtype(self):
        value = np.complex64(1.5 + 2.5j)
        got = qu.json_loads(qu.json_dumps(value))
        self.assertIsInstance(got, np.complex64)
        self.assertEqual(complex(got), complex(value))

    def test_numpy_complex128_keeps_its_dtype(self):
        value = np.complex128(-0.5 + 3.0j)
        got = qu.json_loads(qu.json_dumps(value))
        self.assertIsInstance(got, np.complex128)
        self.assertEqual(complex(got), complex(value))

    def test_numpy_float32_keeps_its_dtype_and_value(self):
        value = np.float32(0.1)
        got = qu.json_loads(qu.json_dumps(value))
        self.assertIsInstance(got, np.float32)
        self.assertEqual(got, value)

    def test_numpy_float64_decodes_as_python_float(self):
        # Documented behaviour: np.float64 is the same C type as a Python float
        # on 64-bit platforms, so the standard encoder writes a plain number and
        # the decoder gives a float back.  No precision is lost.
        got = qu.json_loads(qu.json_dumps(np.float64(0.1)))
        self.assertIsInstance(got, float)
        self.assertEqual(got, 0.1)

    def test_numpy_int32_and_int64_keep_their_dtypes(self):
        for value, dtype in (
            (np.int32(-12345), np.int32),
            (np.int64(2**62), np.int64),
        ):
            with self.subTest(dtype=dtype.__name__):
                got = qu.json_loads(qu.json_dumps(value))
                self.assertIsInstance(got, dtype)
                self.assertEqual(got, value)

    def test_nan_and_infinity_survive(self):
        for value in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(value=value):
                got = qu.json_loads(qu.json_dumps(value))
                if np.isnan(value):
                    self.assertTrue(np.isnan(got))
                else:
                    self.assertEqual(got, value)

### -------------------------------------------------------------------

class TestJsonArrays(QlatUtilsTestCase):
    """``np.ndarray`` round trips."""

    def test_float_array_round_trips(self):
        arr = np.array([1.0, 2.5, -3.0])
        got = qu.json_loads(qu.json_dumps(arr))
        self.assertIsInstance(got, np.ndarray)
        np.testing.assert_array_equal(got, arr)

    def test_nested_and_high_rank_arrays_round_trip(self):
        for shape in ((2, 3), (2, 2, 2), (1, 3, 2, 2)):
            with self.subTest(shape=shape):
                arr = np.arange(float(np.prod(shape))).reshape(shape)
                np.testing.assert_array_equal(qu.json_loads(qu.json_dumps(arr)), arr)

    def test_integer_array_round_trips(self):
        arr = np.array([[1, 2], [3, 4]])
        got = qu.json_loads(qu.json_dumps(arr))
        np.testing.assert_array_equal(got, arr)

    def test_complex_array_round_trips(self):
        arr = np.array([1.0 + 2.0j, -3.0 - 4.0j])
        got = qu.json_loads(qu.json_dumps(arr))
        np.testing.assert_array_equal(got, arr)

    def test_empty_array_round_trips(self):
        arr = np.array([])
        got = qu.json_loads(qu.json_dumps(arr))
        self.assertEqual(got.shape, (0,))

    def test_zero_dimensional_array_round_trips(self):
        got = qu.json_loads(qu.json_dumps(np.array(5.0)))
        self.assertEqual(np.asarray(got).shape, ())
        self.assertEqual(float(got), 5.0)

    def test_array_is_tagged_in_the_text(self):
        payload = json.loads(qu.json_dumps(np.array([1, 2, 3])))
        self.assertEqual(payload[TYPE_TAG], "ndarray")
        self.assertEqual(payload["value"], [1, 2, 3])

### -------------------------------------------------------------------

class TestJsonContainers(QlatUtilsTestCase):
    """Composite values: dicts, lists, coordinates and ranges."""

    def test_nested_containers_round_trip(self):
        value = {"a": [1, 2.5, {"b": 3 + 4j}], "c": {"d": [True, None]}}
        self.assertEqual(qu.json_loads(qu.json_dumps(value)), value)

    def test_mixed_list_keeps_each_element_type(self):
        value = [1, 2.5, 1 + 1j, np.float32(0.5), np.int64(7)]
        got = qu.json_loads(qu.json_dumps(value))
        self.assertEqual(got[0], 1)
        self.assertEqual(got[1], 2.5)
        self.assertEqual(got[2], 1 + 1j)
        self.assertIsInstance(got[3], np.float32)
        self.assertIsInstance(got[4], np.int64)

    def test_coordinate_round_trips(self):
        value = qu.Coordinate([1, -2, 3, -4])
        got = qu.json_loads(qu.json_dumps(value))
        self.assertIsInstance(got, qu.Coordinate)
        self.assertEqual(got, value)

    def test_coordinate_is_tagged_in_the_text(self):
        payload = json.loads(qu.json_dumps(qu.Coordinate([1, 2, 3, 4])))
        self.assertEqual(payload[TYPE_TAG], "Coordinate")
        self.assertEqual(payload["value"], [1, 2, 3, 4])

    def test_float_coordinate_round_trips(self):
        value = qu.CoordinateD([1.5, 2.0, -3.25, 4.0])
        got = qu.json_loads(qu.json_dumps(value))
        self.assertIsInstance(got, qu.CoordinateD)
        self.assertEqual(got, value)

    def test_range_round_trips(self):
        for value in (range(0, 10, 2), range(10, 0, -2), range(0), range(5)):
            with self.subTest(value=value):
                got = qu.json_loads(qu.json_dumps(value))
                self.assertIsInstance(got, range)
                self.assertEqual(list(got), list(value))

    def test_range_is_tagged_in_the_text(self):
        payload = json.loads(qu.json_dumps(range(1, 10, 3)))
        self.assertEqual(payload[TYPE_TAG], "range")
        self.assertEqual(payload["start"], 1)
        self.assertEqual(payload["stop"], 10)
        self.assertEqual(payload["step"], 3)

    def test_a_list_of_coordinates_round_trips(self):
        value = [qu.Coordinate([1, 2, 3, 4]), qu.Coordinate([5, 6, 7, 8])]
        got = qu.json_loads(qu.json_dumps(value))
        self.assertEqual(got, value)

    def test_plain_json_text_decodes_without_tags(self):
        # The decoder must leave an ordinary JSON document untouched.
        self.assertEqual(qu.json_loads("[1, 2, 3]"), [1, 2, 3])
        self.assertEqual(qu.json_loads("{}"), {})
        self.assertEqual(qu.json_loads('{"a": 1}'), {"a": 1})

### -------------------------------------------------------------------

class TestJsonFormatting(QlatUtilsTestCase):
    """The ``indent`` keyword and the exactness of the text."""

    def test_indent_defaults_to_two_spaces(self):
        self.assertEqual(qu.json_dumps({"a": 1}), '{\n  "a": 1\n}')

    def test_indent_none_gives_a_single_line(self):
        self.assertEqual(qu.json_dumps({"a": 1}, indent=None), '{"a": 1}')

    def test_indent_zero_and_a_custom_string(self):
        self.assertEqual(qu.json_dumps({"a": 1}, indent=0), '{\n"a": 1\n}')
        self.assertEqual(qu.json_dumps({"a": 1}, indent="\t"), '{\n\t"a": 1\n}')

    def test_indent_does_not_change_the_decoded_value(self):
        value = {"a": [1, 2, {"b": 1 + 2j}], "c": np.array([1.0, 2.0])}
        pretty = qu.json_loads(qu.json_dumps(value, indent=2))
        compact = qu.json_loads(qu.json_dumps(value, indent=None))
        self.assertEqual(pretty["a"], compact["a"])
        np.testing.assert_array_equal(pretty["c"], compact["c"])

### -------------------------------------------------------------------

class TestJsonErrors(QlatUtilsTestCase):
    """Values the codec must reject, and malformed input."""

    def test_an_unsupported_type_raises_type_error(self):
        for value in (object(), b"bytes", {1, 2}, lambda x: x):
            with self.subTest(value=type(value).__name__):
                with self.assertRaises(TypeError):
                    qu.json_dumps(value)

    def test_malformed_json_raises_json_decode_error(self):
        for text in ("{bad", "[1,", "", '{"a": }'):
            with self.subTest(text=text):
                with self.assertRaises(json.JSONDecodeError):
                    qu.json_loads(text)

    def test_an_unknown_tag_is_left_as_a_plain_dict(self):
        # A tag naming a type the decoder does not know must not crash: the
        # payload is returned as the dict that was written.
        text = '{"value": 1, "__extended_json_type__": "NoSuchType"}'
        self.assertEqual(
            qu.json_loads(text),
            {"value": 1, TYPE_TAG: "NoSuchType"},
        )

    def test_an_ordinary_dict_with_the_tag_key_and_a_known_name(self):
        # This is the documented consequence of tag-by-name: any dict carrying
        # the tag is interpreted, which is why the tag is an unlikely name.
        payload = json.loads(qu.json_dumps({"x": 1}))
        payload[TYPE_TAG] = "complex"
        payload["real"] = 1.0
        payload["imag"] = 2.0
        self.assertEqual(qu.json_loads(json.dumps(payload)), 1 + 2j)

### -------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
