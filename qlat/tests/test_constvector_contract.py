"""Static contract guards for the read-only get_elems_const phase-2 API.\n
The C++ read-only field/selected views return ``ConstVector<M>`` while the
mutable ``get_elems`` accessors keep returning ``Vector<M>``.  These guards
pin those signatures in the installed qlat headers.
"""

import os
import re
import unittest

class TestConstVectorContract(unittest.TestCase):
    """Check the get_elems_const read-only return contract."""

    @classmethod
    def setUpClass(cls):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        cls.core_path = os.path.join(package_root, "qlat", "include", "qlat", "core.h")
        with open(cls.core_path, "r", encoding="utf-8") as fp:
            cls.core_text = fp.read()
        # The erased field-I/O redesign removed the typed DistData I/O path.
        # Scan every installed public qlat header directly (without relying on
        # any forwarding/shim header) to pin that typed DistData accessors are
        # not reintroduced.
        cls.installed_header_texts = {}
        include_root = os.path.join(package_root, "qlat", "include", "qlat")
        for dirpath, _dirnames, filenames in os.walk(include_root):
            for filename in filenames:
                if not filename.endswith((".h", ".hpp")):
                    continue
                path = os.path.join(dirpath, filename)
                with open(path, "r", encoding="utf-8") as fp:
                    cls.installed_header_texts[path] = fp.read()
        cls.vector_gpu_path = os.path.join(
            package_root,
            "qlat",
            "include",
            "qlat",
            "vector_utils",
            "utils_vector_GPU.h",
        )
        with open(cls.vector_gpu_path, "r", encoding="utf-8") as fp:
            cls.vector_gpu_text = fp.read()

    def test_get_elems_const_returns_constvector(self):
        const_sigs = re.findall(
            r"qacc\s+ConstVector<M>\s+get_elems_const\s*\(", self.core_text
        )
        self.assertEqual(len(const_sigs), 4)
        self.assertEqual(
            len(re.findall(r"qacc\s+Vector<M>\s+get_elems_const\s*\(", self.core_text)),
            0,
        )
        self.assertEqual(
            len(re.findall(r"return\s+ConstVector<M>\s*\(\s*&", self.core_text)),
            4,
        )
        self.assertNotIn("Be cautious about the const property", self.core_text)

    def test_mutable_get_elems_stays_vector(self):
        mutable_sigs = re.findall(r"qacc\s+Vector<M>\s+get_elems\s*\(", self.core_text)
        self.assertEqual(len(mutable_sigs), 4)
        self.assertEqual(
            len(re.findall(r"return\s+Vector<M>\s*\(\s*&", self.core_text)), 4
        )

    def test_get_data_const_signatures(self):
        self.assertEqual(
            len(
                re.findall(
                    r"ConstVector<M>\s+get_data_const\s*\(\s*const\s+"
                    r"SelectedPointsT<M>&",
                    self.core_text,
                )
            ),
            1,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"qacc\s+ConstVector<M>\s+get_data_const\s*\(\s*const\s+"
                    r"FieldT<M>&",
                    self.core_text,
                )
            ),
            1,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"ConstVector<M>\s+get_data_const\s*\(\s*const\s+"
                    r"SelectedFieldT<M>&",
                    self.core_text,
                )
            ),
            1,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"Vector<M>\s+get_data\s*\(\s*const\s+SelectedPointsT<M>&",
                    self.core_text,
                )
            ),
            1,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"qacc\s+Vector<M>\s+get_data\s*\(\s*const\s+FieldT<M>&",
                    self.core_text,
                )
            ),
            1,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"Vector<M>\s+get_data\s*\(\s*const\s+SelectedFieldT<M>&",
                    self.core_text,
                )
            ),
            1,
        )

    def test_get_data_const_dist_and_gpu_signatures(self):
        # The typed DistData I/O path was removed by the erased-I/O redesign;
        # no installed public qlat header may reintroduce typed
        # ConstVector/Vector DistData accessors.
        offenders = []
        for path, text in sorted(self.installed_header_texts.items()):
            if re.search(r"\bDistData\b", text):
                offenders.append(
                    os.path.relpath(
                        path,
                        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    )
                )
        self.assertEqual(offenders, [])
        self.assertEqual(
            len(
                re.findall(
                    r"ConstVector<Ty>\s+get_data_const\s*\(\s*const\s+"
                    r"vector_gpu<Ty>&",
                    self.vector_gpu_text,
                )
            ),
            1,
        )
        self.assertEqual(
            len(
                re.findall(
                    r"Vector<Ty>\s+get_data\s*\(\s*vector_gpu<Ty>&",
                    self.vector_gpu_text,
                )
            ),
            1,
        )

    def test_get_elems_const_local_callers_are_read_only(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        roots = [
            os.path.join(package_root, "qlat", "include", "qlat"),
            os.path.join(package_root, "qlat", "lib"),
        ]
        pattern = re.compile(
            r"(?<!Const)\bVector\s*<[^;{}]*?=\s*[^;{}]*?get_elems_const\s*\(",
            re.DOTALL,
        )
        offenders = []
        for root in roots:
            for dirpath, _dirnames, filenames in os.walk(root):
                for filename in filenames:
                    if not filename.endswith((".h", ".hpp", ".cpp", ".cc")):
                        continue
                    path = os.path.join(dirpath, filename)
                    with open(path, "r", encoding="utf-8") as fp:
                        text = fp.read()
                    for match in pattern.finditer(text):
                        line_no = text.count("\n", 0, match.start()) + 1
                        line_start = text.rfind("\n", 0, match.start()) + 1
                        line_end = text.find("\n", match.start())
                        if text[line_start:line_end].lstrip().startswith("//"):
                            continue
                        offenders.append(f"{path}:{line_no}")
        self.assertEqual(offenders, [])

if __name__ == "__main__":
    unittest.main()
