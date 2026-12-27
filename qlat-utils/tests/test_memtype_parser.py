"""MemType name parsing helpers exposed by ``qlat_utils.types``.\n
``parse_mem_type_name`` accepts the five C++ ``MemType`` names (any case, with
or without underscores) and returns the enum value; ``mem_type_to_name``
returns the canonical lowercase ``show()`` spelling.  These helpers back the
Python-side ``set_mem_type`` argument validation, so the exact spellings and
error messages are part of the contract.
"""

import unittest

import qlat_utils as qu

class TestMemTypeParser(unittest.TestCase):
    def test_all_five_names_and_spellings_round_trip(self):
        cases = (
            ("Cpu", "cpu"),
            ("cpu", "cpu"),
            ("CPU", "cpu"),
            ("cPu", "cpu"),
            ("Acc", "acc"),
            ("acc", "acc"),
            ("ACC", "acc"),
            ("Both", "both"),
            ("both", "both"),
            ("BOTH", "both"),
            ("Comm", "comm"),
            ("comm", "comm"),
            ("COMM", "comm"),
            ("CommAcc", "comm_acc"),
            ("comm_acc", "comm_acc"),
            ("commacc", "comm_acc"),
            ("Comm_Acc", "comm_acc"),
            ("COMM_ACC", "comm_acc"),
            ("cOmM_aCc", "comm_acc"),
        )
        values = {}
        expected_values = {
            "cpu": 0,
            "acc": 1,
            "both": 2,
            "comm": 3,
            "comm_acc": 4,
        }
        for name, expected in cases:
            with self.subTest(name=name):
                value = qu.types.parse_mem_type_name(name)
                self.assertIsInstance(value, int)
                self.assertEqual(int(value), expected_values[expected])
                self.assertEqual(qu.types.mem_type_to_name(value), expected)
                if expected in values:
                    self.assertEqual(value, values[expected])
                else:
                    values[expected] = value
        self.assertEqual(
            sorted(values),
            ["acc", "both", "comm", "comm_acc", "cpu"],
        )
        self.assertEqual(len(set(values.values())), 5)

    def test_invalid_names_raise_value_error(self):
        for bad in (
            "",
            "gpu",
            "gpu_acc",
            "cpu ",
            " cpu",
            "comm-acc",
            "comm acc",
            "bothx",
            "uvm",
            "Uvm",
            "UvM",
            "UVM",
            "SIZE",
            "None",
            "0",
        ):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError) as ctx:
                    qu.types.parse_mem_type_name(bad)
                self.assertEqual(
                    str(ctx.exception),
                    f"set_mem_type: invalid mem_type {bad!r}; expected one of "
                    "Cpu, Acc, Both, Comm, CommAcc",
                )

    def test_non_string_argument_raises_type_error(self):
        for bad in (0, 1, 1.0, None, b"cpu", ["cpu"], ("cpu",), True):
            with self.subTest(bad=bad):
                with self.assertRaises(TypeError) as ctx:
                    qu.types.parse_mem_type_name(bad)
                self.assertEqual(
                    str(ctx.exception),
                    f"set_mem_type: mem_type must be a str, got {type(bad).__name__}",
                )

    def test_mem_type_to_name_rejects_unknown_values(self):
        for bad in (-1, 5, 6, 7, 99, 1000):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError) as ctx:
                    qu.types.mem_type_to_name(bad)
                self.assertEqual(
                    str(ctx.exception),
                    "mem_type_to_name: invalid MemType value",
                )

if __name__ == "__main__":
    unittest.main()
