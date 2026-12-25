"""Static guards for explicit MemType::Both wrapper support and rejections."""

import os
import re
import unittest

class TestMemTypeBothContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        cls.core_text = open(
            os.path.join(package_root, "qlat", "include", "qlat", "core.h"),
            "r",
            encoding="utf-8",
        ).read()
        cls.field_gpu_text = open(
            os.path.join(
                package_root,
                "qlat",
                "include",
                "qlat",
                "vector_utils",
                "utils_field_gpu.h",
            ),
            "r",
            encoding="utf-8",
        ).read()
        cls.vector_gpu_text = open(
            os.path.join(
                package_root,
                "qlat",
                "include",
                "qlat",
                "vector_utils",
                "utils_vector_GPU.h",
            ),
            "r",
            encoding="utf-8",
        ).read()
        cls.selected_field_text = open(
            os.path.join(package_root, "qlat", "lib", "selected-field.cpp"),
            "r",
            encoding="utf-8",
        ).read()
        cls.core_lib_text = open(
            os.path.join(package_root, "qlat", "lib", "core.cpp"),
            "r",
            encoding="utf-8",
        ).read()

    def test_api_functions_with_static_state_are_out_of_line(self):
        include_root = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "qlat",
            "include",
            "qlat",
        )
        headers = {}
        for root, _dirs, files in os.walk(include_root):
            for name in files:
                if name.endswith(".h"):
                    path = os.path.join(root, name)
                    with open(path, "r", encoding="utf-8") as f:
                        headers[path] = f.read()
        self.assertGreater(len(headers), 0)
        for path, text in headers.items():
            self.assertNotIn("API inline", text, path)
            self.assertNotRegex(text, r"API\s+static\b[^;{}]*\{", path)
        all_text = "".join(headers.values())
        moved = (
            "get_field_init",
            "get_geometry_node_internal",
            "get_comm_plan_cache",
            "get_va_matrices",
            "get_muonline_interps",
            "get_all_shuffled_fields_writer",
            "get_gm_force_magnitudes_list",
            "get_mpi_data_type_cache",
            "get_log_idx",
            "get_result_path",
            "gxxCalc",
            "psiFromV",
            "expand_tags",
            "get_io_vec_cache",
            "get_smear_gauge_cache",
            "mcg_signature_enabled",
        )
        for name in moved:
            self.assertRegex(
                all_text,
                rf"API\s+(?:static\s+)?[^;{{}}]*\b{name}\s*\(",
                name,
            )
        lib_root = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "qlat",
            "lib",
        )
        for root, _dirs, files in os.walk(lib_root):
            for name in files:
                if not name.endswith(".cpp"):
                    continue
                with open(os.path.join(root, name), "r", encoding="utf-8") as f:
                    text = f.read()
                self.assertNotRegex(
                    text,
                    r"\binline\b[^;{}]*\b(expand_tags|get_io_vec_cache)\s*\(",
                    name,
                )

    def test_core_parent_sync_and_acc_accessors(self):
        for name in (
            "sync_to_acc",
            "sync_to_cpu",
            "get_data_acc",
            "get_data_acc_const",
        ):
            self.assertGreaterEqual(
                len(re.findall(rf"\b{name}\s*\(", self.core_text)), 4, name
            )
        for name in (
            "get_elems_acc",
            "get_elems_acc_const",
            "data_acc",
        ):
            self.assertIn(name, self.core_text)
        self.assertIn("FieldRank", self.core_text)
        self.assertIn("struct API FieldSelection", self.core_text)
        self.assertIn("struct API PointsSelection", self.core_text)

    def test_field_gpu_wrappers_reject_both(self):
        self.assertGreaterEqual(self.field_gpu_text.count("MemType::Both"), 8)
        self.assertIn(
            "Qassert(mem_type != MemType::Both);",
            self.field_gpu_text,
        )
        self.assertIn(
            "Qassert(f.get_mem_type() != MemType::Both);",
            self.field_gpu_text,
        )
        self.assertIn(
            "Qassert(type != MemType::Both);",
            self.field_gpu_text,
        )

    def test_vector_gpu_rejects_both(self):
        self.assertIn(
            "Qassert(mem != MemType::Both);",
            self.vector_gpu_text,
        )
        self.assertGreaterEqual(
            self.vector_gpu_text.count("vp.get_mem_type() != MemType::Both"), 2
        )

    def test_wrappers_do_not_probe_both(self):
        self.assertNotRegex(self.core_text, r"\.(field|geo)\.mem_type\b")
        self.assertNotIn("field.mem_type", self.core_text)
        self.assertNotIn("qassert(field.mem_type", self.core_text)
        self.assertIn("get_mem_type()", self.core_text)
        # Selection metadata (PointsSelection::xgs and the four FieldSelection
        # containers) is explicitly dual-buffer Both on CUDA/HIP so host
        # builders and device kernels stay in sync.  The metadata-selection
        # pattern is `is_both_dual_mem_type(MemType::Both) ? Both : Cpu`
        # (or the shared selection_metadata_mem_type() helper); that is the
        # only allowed mention of Both in these files.  Payload wrappers must
        # still never probe, set, or compare a payload to Both.
        both_pattern = re.compile(r"is_both_dual_mem_type\(\s*MemType::Both\s*\)")
        for text, name in (
            (self.selected_field_text, "lib/selected-field.cpp"),
            (self.core_lib_text, "lib/core.cpp"),
        ):
            leftover = both_pattern.sub("", text)
            self.assertNotIn("MemType::Both", leftover, name)
        self.assertNotRegex(self.selected_field_text, r"\.(field|geo)\.mem_type\b")
        self.assertNotRegex(self.core_lib_text, r"\.mem_type\b")
        self.assertIn("sync_after_write", self.selected_field_text)
        self.assertIn("qmem_for", self.selected_field_text)
        self.assertIn("sync_after_write", self.core_text)
        self.assertIn("get_copy_exec_mem_type", self.core_text)

    def test_cython_and_pxd_do_not_reference_p_acc(self):
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        package_dir = os.path.join(package_root, "qlat")
        suffixes = (".pyx", ".pxd")
        checked = 0
        for root, _dirs, files in os.walk(package_dir):
            for filename in files:
                if not filename.endswith(suffixes):
                    continue
                path = os.path.join(root, filename)
                checked += 1
                with open(path, "r", encoding="utf-8") as f:
                    text = f.read()
                self.assertNotIn("p_acc", text, path)
        self.assertGreater(checked, 0)

if __name__ == "__main__":
    unittest.main()
