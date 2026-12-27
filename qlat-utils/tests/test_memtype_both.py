"""C++ contract checks for explicit MemType::Both containers."""

import os
import subprocess
import tempfile
import unittest

from tests.test_vector_cpp import find_cxx, find_include_and_lib_dirs

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
CPP_SOURCE = os.path.join(TESTS_DIR, "test_memtype_both.cpp")

def compile_header_probe(compiler, include_dir, source):
    with tempfile.TemporaryDirectory(prefix="qlat-utils-memory-header-") as tmpdir:
        source_path = os.path.join(tmpdir, "memory-probe.cpp")
        obj = os.path.join(tmpdir, "memory-probe.o")
        with open(source_path, "w", encoding="utf-8") as f:
            f.write(source)
        command = compiler + [
            "-std=c++17",
            "-O0",
            "-fno-strict-aliasing",
            f"-I{include_dir}",
            "-c",
            source_path,
            "-o",
            obj,
        ]
        result = subprocess.run(command, capture_output=True, text=True, timeout=120)
        return command, result

class TestMemTypeBoth(unittest.TestCase):
    def test_api_functions_with_static_state_are_out_of_line(self):
        include_dir, _lib_dir = find_include_and_lib_dirs()
        if not os.path.isdir(include_dir):
            self.skipTest(f"qlat-utils headers not available at {include_dir}")
        header_dir = os.path.join(include_dir, "qlat-utils")
        headers = []
        for name in os.listdir(header_dir):
            if name.endswith(".h"):
                path = os.path.join(header_dir, name)
                with open(path, "r", encoding="utf-8") as f:
                    text = f.read()
                headers.append((name, text))
        self.assertGreater(len(headers), 0)
        for name, text in headers:
            self.assertNotIn("API inline", text, name)
            self.assertNotRegex(text, r"API\s+static\b[^;{}]*\{", name)
        all_text = "".join(text for _name, text in headers)
        self.assertIn("API std::set<CacheBase*>& get_all_caches();", all_text)
        source_dir = os.path.join(os.path.dirname(TESTS_DIR), "qlat_utils", "lib")
        source = {}
        if os.path.isdir(source_dir):
            for name in os.listdir(source_dir):
                if name.endswith(".cpp"):
                    with open(
                        os.path.join(source_dir, name), "r", encoding="utf-8"
                    ) as f:
                        source[name] = f.read()
        if source:
            names = {
                "get_all_caches": "cache.cpp",
                "get_verbose_level": "env.cpp",
                "get_default_mem_type": "qacc.cpp",
                "qacc_num_threads": "qacc.cpp",
                "get_all_qfile": "qar.cpp",
                "get_global_rng_state": "rng-state.cpp",
                "get_display_ptr": "utils.cpp",
                "get_is_directory_cache": "utils-io.cpp",
                "get_mem_chunk_size": "vector.cpp",
                "get_mem_stats": "vector.cpp",
                "get_timer_database": "timer.cpp",
                "get_instance_box": "matrix-hmc.cpp",
                "get_sync_node_rs_local": "mpi-auto.cpp",
            }
            for func, filename in names.items():
                self.assertIn(filename, source)
                self.assertNotRegex(
                    source[filename],
                    rf"\binline\b[^;{{}}]*\b{func}\s*\(",
                    f"{filename}: {func}",
                )

    def test_cython_and_pxd_do_not_reference_p_acc(self):
        package_dir = os.path.join(os.path.dirname(TESTS_DIR), "qlat_utils")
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
                self.assertNotIn("memory_bank_alignment", text, path)
                self.assertNotIn("memory_bank_", text, path)
                self.assertNotIn("memory_index", text, path)
                self.assertNotIn("MemoryView", text, path)
                self.assertNotIn("cppclass Memory", text, path)
        self.assertGreater(checked, 0)

    def test_memory_header_public_surface(self):
        include_dir, _lib_dir = find_include_and_lib_dirs()
        path = os.path.join(include_dir, "qlat-utils", "memory.h")
        device_path = os.path.join(include_dir, "qlat-utils", "memory-device.h")
        if not os.path.isfile(path):
            self.skipTest(f"qlat-utils memory.h not available at {path}")
        self.assertTrue(
            os.path.isfile(device_path),
            f"installed memory-device.h not available at {device_path}",
        )
        with open(path, "r", encoding="utf-8") as f:
            text = f.read()
        with open(device_path, "r", encoding="utf-8") as f:
            device_text = f.read()
        forbidden = (
            "struct Memory",
            "MemoryViewMap",
            "get_memory_bank",
            "memory_bank_",
            "get_memory_view_map",
            "MemCache",
            "MemoryStats",
            "alloc_mem_alloc",
            "free_mem_free",
            "get_mem_cache",
            "mk_mem_cache_vec",
            "memory_view_copy_construct",
            "memory_view_move_construct",
            "memory_view_swap_impl",
            "memory_view_clear_impl",
            "get_mem_stats",
            "get_mem_chunk_size",
            "get_chunked_mem_size",
            "get_mem_cache_max_size",
            "get_alloc_mem_max_size",
            "get_effective_alignment",
            "return get_alignment(MemType::Cpu)",
            "is_view",
            "set_view",
            "adopt_borrowed",
            "is_slot_borrowed",
        )
        for token in forbidden:
            self.assertNotIn(token, text, token)
            self.assertNotIn(token, device_text, token)
        self.assertNotIn("find_bank_slot", text)
        self.assertIn("memory_view_find_bank_slot", device_text)
        self.assertIn("adopt_external", text)
        self.assertIn("is_slot_external", text)
        required = (
            "struct API MemoryView",
            "alloc_mem",
            "free_mem",
            "copy_mem",
            "set_mem",
            "get_alignment",
            "get_eff_mem_type",
            "is_host_accessible",
            "is_device_accessible",
            "get_comm_mem_type",
            "is_same_comm_mem_type",
            "get_copy_exec_mem_type",
            "sync_after_write",
            "clear_mem_cache",
            "clear_all_caches",
            "displayln_malloc_stats",
            "get_view_count",
            "acquire_view",
            "release_view",
            "assert_no_host_views",
            "check_set_mem_type",
        )
        for token in required:
            self.assertIn(token, text, token)
        for header in (
            "vector.h",
            "handle.h",
            "utils.h",
            "qacc-func.h",
            "cache.h",
        ):
            self.assertNotIn(f"#include <qlat-utils/{header}>", text, header)
            self.assertNotIn(f"#include <qlat-utils/{header}>", device_text, header)
        vector_path = os.path.join(include_dir, "qlat-utils", "vector.h")
        self.assertTrue(os.path.isfile(vector_path), vector_path)
        with open(vector_path, "r", encoding="utf-8") as f:
            vector_text = f.read()
        self.assertNotIn("is_view", vector_text)
        self.assertNotIn("set_view", vector_text)
        self.assertNotIn("adopt_borrowed", vector_text)
        self.assertNotIn("is_slot_borrowed", vector_text)
        self.assertNotIn("alloc_mem(", vector_text)
        self.assertNotIn("free_mem(", vector_text)
        self.assertNotIn("adopt_owned(NULL", vector_text)
        self.assertIn("Shared owned slots may change type in place", vector_text)
        self.assertIn("memory_view.set_mem_type", vector_text)
        self.assertNotIn("memory_view.set_slot_mem_type", vector_text)
        self.assertIn("relocate_non_plain_elements", vector_text)
        for token in (
            "get_view_count",
            "acquire_view",
            "release_view",
            "assert_no_host_views",
            "is_host_accessible",
            "is_device_accessible",
            "is_plain_vector_element",
            "ensure_acc",
            "ensure_cpu",
            "get_device_ptr",
            "stage_acc_copy",
            "stage_cpu_copy",
            "HostReadView",
            "with_host_write",
            "memory_access_detail",
        ):
            self.assertIn(token, vector_text, token)
        self.assertIn(
            "ValueError: vector: non-plain element type is Cpu-only", vector_text
        )
        self.assertIn(
            "ValueError: box: non-plain element type is Cpu-only", vector_text
        )
        # The removed Acc/CommAcc -> managed fallback for non-plain containers
        # must not be reintroduced.
        self.assertNotIn("MemType::Uvm", vector_text)
        self.assertNotIn("get_eff_mem_type(type) == MemType::Acc", vector_text)
        self.assertNotIn("vec = *this;", vector_text)
        self.assertNotIn("self->memory_view.swap(vec.memory_view)", vector_text)
        source_internal = os.path.join(
            os.path.dirname(TESTS_DIR), "qlat_utils", "lib", "memory-internal.h"
        )
        if os.path.isfile(source_internal):
            with open(source_internal, "r", encoding="utf-8") as f:
                internal_text = f.read()
            self.assertNotRegex(internal_text, r"ref_count\s*<\s*0")
            self.assertNotRegex(internal_text, r"return\s*-\s*ref_count")
            self.assertNotRegex(internal_text, r"ref_count\s*=\s*-")
            self.assertNotIn("borrowed", internal_text)
            self.assertIn("Long ref_count = 0;", internal_text)
            self.assertIn("bool is_external_memory = false;", internal_text)
            self.assertIn("Long view_count = 0;", internal_text)
            self.assertLess(
                internal_text.index("Long view_count = 0;"),
                internal_text.index("private:"),
            )
            self.assertIn("Long get_view_count() const", internal_text)
            self.assertIn("void add_view()", internal_text)
            self.assertIn("void release_view()", internal_text)
            self.assertIn(
                "void assert_no_host_views(const char* operation) const",
                internal_text,
            )
            self.assertIn("Memory() = default;", internal_text)
            self.assertIn("explicit Memory(const Long size_", internal_text)
            self.assertIn(
                "Memory(void* p_, void* p_acc_, const Long size_", internal_text
            )
            self.assertIn("Memory(const Memory&) = delete;", internal_text)
            self.assertIn("Memory& operator=(const Memory&) = delete;", internal_text)
            self.assertIn("Memory(Memory&& other) noexcept", internal_text)
            self.assertIn("Memory& operator=(Memory&& other) noexcept", internal_text)
            self.assertIn("~Memory() { free_owned_storage(); }", internal_text)
            self.assertIn("void swap(Memory& other) noexcept", internal_text)
            self.assertIn("void clear()", internal_text)
            self.assertIn("void reset()", internal_text)
            self.assertIn("void clear_storage(const MemType target)", internal_text)
            self.assertIn("void add_ref()", internal_text)
            self.assertIn("bool release_ref()", internal_text)
            self.assertIn("void increase_ref_count()", internal_text)
            self.assertIn("bool decrease_ref_count()", internal_text)
            self.assertIn("void set_mem_type(const MemType target)", internal_text)
            self.assertIn("void set_zero() const", internal_text)
            self.assertIn("void copy_from(const Memory& src", internal_text)
            self.assertNotIn("Memory(const Memory& other)", internal_text)
            self.assertNotIn("operator=(const Memory& other)", internal_text)
            self.assertNotIn("is_external_memory_(true)", internal_text)
            set_mem_type_start = internal_text.index(
                "void set_mem_type(const MemType target)"
            )
            set_mem_type_end = internal_text.index(
                "friend struct MemoryView;", set_mem_type_start
            )
            set_mem_type_text = internal_text[set_mem_type_start:set_mem_type_end]
            self.assertLess(internal_text.index("private:"), set_mem_type_start)
            self.assertIn("is_external_memory", set_mem_type_text)
            self.assertIn("qerr(", set_mem_type_text)
            self.assertIn("view_count", set_mem_type_text)
            self.assertIn("BufferError", set_mem_type_text)
            self.assertIn("host view", set_mem_type_text)
            self.assertNotIn("ref_count == 1", set_mem_type_text)
        source_vector = os.path.join(
            os.path.dirname(TESTS_DIR), "qlat_utils", "lib", "vector.cpp"
        )
        if os.path.isfile(source_vector):
            with open(source_vector, "r", encoding="utf-8") as f:
                vector_source_text = f.read()
            self.assertNotIn("MemoryView::is_view", vector_source_text)
            self.assertNotIn("MemoryView::adopt_borrowed", vector_source_text)
            self.assertNotIn("is_slot_borrowed", vector_source_text)
            self.assertNotIn("m.borrowed", vector_source_text)
            self.assertNotIn("m.ref_count = -1", vector_source_text)
            self.assertIn("MemoryView::adopt_external", vector_source_text)
            self.assertIn("memory_view_find_bank_slot", vector_source_text)
            self.assertIn("is_slot_external", vector_source_text)
            self.assertIn("MemoryView::adopt_owned(const Long size", vector_source_text)
            self.assertIn("m.add_ref()", vector_source_text)
            self.assertIn("m.release_ref()", vector_source_text)
            self.assertIn("m.set_mem_type(mem_type)", vector_source_text)
            self.assertIn("m.clear_storage(mem_type)", vector_source_text)
            self.assertIn("void MemoryView::set_mem_type(", vector_source_text)
            self.assertIn("Long MemoryView::get_view_count() const", vector_source_text)
            self.assertIn("void MemoryView::acquire_view() const", vector_source_text)
            self.assertIn("void MemoryView::release_view() const", vector_source_text)
            self.assertIn(
                "void MemoryView::assert_no_host_views(const char* operation) const",
                vector_source_text,
            )
            self.assertIn(
                "void MemoryView::check_set_mem_type(const MemType mem_type) const",
                vector_source_text,
            )
            self.assertIn("m.assert_no_host_views(", vector_source_text)
            self.assertIn(
                "bool is_host_accessible(const MemType mem_type)", vector_source_text
            )
            self.assertIn(
                "bool is_device_accessible(const MemType mem_type)", vector_source_text
            )
            self.assertIn("memory_bank_refresh_views(memory_index)", vector_source_text)
            self.assertNotIn("memory_bank_set_mem_type", vector_source_text)
            self.assertIn(
                "Memory new_memory(size, mem_type, alignment)", vector_source_text
            )
            self.assertIn(
                "Memory new_memory(p, p_acc, size, mem_type, alignment)",
                vector_source_text,
            )
            self.assertNotIn("MemoryView::adopt_owned(void*", vector_source_text)
            self.assertNotIn("free_mem(m.p", vector_source_text)
            self.assertNotIn("is_external_memory,", vector_source_text)
        self.assertIn("#include <qlat-utils/memory-device.h>", text)
        self.assertIn("#include <qlat-utils/memory.h>", device_text)
        self.assertIn("API void set_mem_type(const MemType mem_type) const;", text)
        self.assertIn("API void set_slot_mem_type(const MemType mem_type) const;", text)
        for declaration in (
            "API Long get_view_count() const;",
            "API void acquire_view() const;",
            "API void release_view() const;",
            "API void assert_no_host_views(const char* operation) const;",
            "API void check_set_mem_type(const MemType mem_type) const;",
            "API bool is_host_accessible(const MemType mem_type);",
            "API bool is_device_accessible(const MemType mem_type);",
        ):
            self.assertIn(declaration, text, declaration)
        # memory.h holds declarations only for the device/qacc items; the
        # installed internal memory-device.h holds their inline definitions.
        for label, header_text in (
            ("memory.h", text),
            ("memory-device.h", device_text),
        ):
            self.assertNotRegex(header_text, r"\bAPI\s+inline\b", label)
            self.assertNotRegex(header_text, r"(?m)^\s*inline\b", label)
        moved_inline = (
            "get_alignment",
            "get_mem_type_comm_use_acc",
            "is_same_mem_type",
            "get_eff_mem_type",
            "is_host_accessible",
            "is_device_accessible",
            "get_comm_mem_type",
            "is_same_comm_mem_type",
            "get_copy_exec_mem_type",
            "sync_after_write",
            "displayln_malloc_stats",
        )
        for name in moved_inline:
            self.assertRegex(text, rf"API\s+[^;{{}}]*\b{name}\s*\(", name)
            self.assertNotRegex(
                text, rf"(?m)^\s*(API\s+)?inline\s+[^;{{}}]*\b{name}\s*\(", name
            )
        for declaration in (
            "qacc bool is_both_dual_mem_type(const MemType mem_type);",
            "qacc MemType get_storage_mem_type(const MemType mem_type);",
            "qacc void* data() const;",
            "qacc void* data_acc() const;",
            "qacc void* get_p_acc() const;",
            "qacc bool null() const;",
            "qacc MemoryView();",
            "API MemoryView();",
            "#ifdef QLAT_IN_ACC",
        ):
            self.assertIn(declaration, text, declaration)
        for token in (
            "MemoryView::",
            "return mem_type == MemType::Both;",
            "return mem_type == MemType::Both ? MemType::Cpu : mem_type;",
            "qassert(ptr != NULL);",
            "qassert(p != NULL);",
            "qassert(p_acc != NULL);",
            "memory_index = other.memory_index;",
            "tmp_memory_index",
            "tmp_p_acc",
        ):
            self.assertNotIn(
                token, text, f"memory.h still contains inline body: {token}"
            )
        for definition in (
            "qacc bool is_both_dual_mem_type(const MemType mem_type)",
            "qacc MemType get_storage_mem_type(const MemType mem_type)",
            "qacc void* MemoryView::data() const",
            "qacc void* MemoryView::data_acc() const",
            "qacc void* MemoryView::get_p_acc() const",
            "qacc bool MemoryView::null() const",
            "qacc MemoryView::MemoryView()",
            "qacc MemoryView::MemoryView(const MemoryView& other)",
            "qacc MemoryView::MemoryView(MemoryView&& other) noexcept",
            "qacc MemoryView& MemoryView::operator=(const MemoryView& other)",
            "qacc MemoryView& MemoryView::operator=(MemoryView&& other) noexcept",
            "qacc MemoryView::~MemoryView()",
            "qacc void MemoryView::swap(MemoryView& other) noexcept",
            "#ifdef QLAT_IN_ACC",
        ):
            self.assertIn(definition, device_text, definition)

    def test_memory_header_self_contained(self):
        compiler = find_cxx()
        if compiler is None:
            self.skipTest("no C++ compiler available for the memory header probe")
        include_dir, _lib_dir = find_include_and_lib_dirs()
        header = os.path.join(include_dir, "qlat-utils", "memory.h")
        if not os.path.isfile(header):
            self.skipTest(f"qlat-utils memory.h not available at {header}")
        probe = (
            "#include <qlat-utils/memory.h>\n"
            "\n"
            "using namespace qlat;\n"
            "\n"
            "void probe()\n"
            "{\n"
            "  MemoryView mv;\n"
            "  mv.clear();\n"
            "  void* p = alloc_mem(64, MemType::Cpu, 64);\n"
            "  set_mem(p, 1, 64, MemType::Cpu);\n"
            "  copy_mem(p, MemType::Cpu, p, MemType::Cpu, 64);\n"
            "  free_mem(p, 64, MemType::Cpu, 64);\n"
            "  const MemType mt = get_eff_mem_type(MemType::Both);\n"
            "  (void)mt;\n"
            "  (void)get_alignment(MemType::Cpu);\n"
            "  (void)get_mem_type_comm_use_acc();\n"
            "  (void)is_same_mem_type(MemType::Cpu, MemType::Cpu);\n"
            "  (void)is_host_accessible(MemType::Cpu);\n"
            "  (void)is_device_accessible(MemType::Cpu);\n"
            "  (void)is_both_dual_mem_type(MemType::Both);\n"
            "  (void)get_storage_mem_type(MemType::Cpu);\n"
            "  (void)get_comm_mem_type(MemType::Cpu);\n"
            "  (void)is_same_comm_mem_type(MemType::Cpu, MemType::Cpu);\n"
            "  (void)get_copy_exec_mem_type(MemType::Cpu, MemType::Cpu);\n"
            "  if (false) {\n"
            "    (void)mv.data();\n"
            "    (void)mv.data_acc();\n"
            "    (void)mv.get_p_acc();\n"
            "    (void)mv.null();\n"
            "    (void)mv.get_view_count();\n"
            "    mv.acquire_view();\n"
            "    mv.release_view();\n"
            '    mv.assert_no_host_views("probe");\n'
            "    mv.check_set_mem_type(MemType::Cpu);\n"
            "  }\n"
            "  if (false) {\n"
            "    sync_after_write(mv, MemType::Cpu);\n"
            "  }\n"
            "}\n"
        )
        with tempfile.TemporaryDirectory(prefix="qlat-utils-memory-header-") as tmpdir:
            source = os.path.join(tmpdir, "memory-probe.cpp")
            obj = os.path.join(tmpdir, "memory-probe.o")
            with open(source, "w", encoding="utf-8") as f:
                f.write(probe)
            command = compiler + [
                "-std=c++17",
                "-O0",
                "-fno-strict-aliasing",
                f"-I{include_dir}",
                "-c",
                source,
                "-o",
                obj,
            ]
            result = subprocess.run(
                command, capture_output=True, text=True, timeout=120
            )
            self.assertEqual(
                result.returncode,
                0,
                "memory.h self-containment probe failed:\n"
                f"command: {command}\n{result.stdout}\n{result.stderr}",
            )

    def test_memory_device_header_self_contained(self):
        compiler = find_cxx()
        if compiler is None:
            self.skipTest("no C++ compiler available for the memory device probe")
        include_dir, _lib_dir = find_include_and_lib_dirs()
        header = os.path.join(include_dir, "qlat-utils", "memory-device.h")
        if not os.path.isfile(header):
            self.skipTest(f"qlat-utils memory-device.h not available at {header}")
        body = (
            "using namespace qlat;\n"
            "\n"
            "void probe()\n"
            "{\n"
            "  MemoryView mv;\n"
            "  mv.clear();\n"
            "  (void)is_both_dual_mem_type(MemType::Both);\n"
            "  (void)get_storage_mem_type(MemType::Cpu);\n"
            "  if (false) {\n"
            "    (void)mv.data();\n"
            "    (void)mv.data_acc();\n"
            "    (void)mv.get_p_acc();\n"
            "    (void)mv.null();\n"
            "  }\n"
            "}\n"
        )
        for label, includes in (
            ("memory-device.h", "#include <qlat-utils/memory-device.h>\n"),
            (
                "memory-device-first",
                (
                    "#include <qlat-utils/memory-device.h>\n"
                    "#include <qlat-utils/memory.h>\n"
                ),
            ),
            (
                "memory-first",
                (
                    "#include <qlat-utils/memory.h>\n"
                    "#include <qlat-utils/memory-device.h>\n"
                ),
            ),
        ):
            command, result = compile_header_probe(
                compiler, include_dir, includes + "\n" + body
            )
            self.assertEqual(
                result.returncode,
                0,
                f"{label} self-containment probe failed:\n"
                f"command: {command}\n{result.stdout}\n{result.stderr}",
            )

    def test_constant_boxes_are_both(self):
        package_dir = os.path.join(os.path.dirname(TESTS_DIR), "qlat_utils")
        header = os.path.join(package_dir, "include", "qlat-utils", "matrix.h")
        source = os.path.join(package_dir, "lib", "matrix-hmc.cpp")
        if not (os.path.isfile(header) and os.path.isfile(source)):
            self.skipTest("qlat-utils matrix sources not available")
        with open(header, "r", encoding="utf-8") as f:
            header_text = f.read()
        with open(source, "r", encoding="utf-8") as f:
            source_text = f.read()
        for label, text in (("matrix.h", header_text), ("matrix-hmc.cpp", source_text)):
            self.assertNotIn("MemType::Uvm", text, label)
            self.assertIn("MemType::Both", text, label)
        self.assertIn("SpinMatrixConstantsT", header_text)
        self.assertIn("ColorMatrixConstants", source_text)

    def test_cython_memtype_and_latdata_surface(self):
        package_dir = os.path.join(os.path.dirname(TESTS_DIR), "qlat_utils")
        with open(
            os.path.join(package_dir, "everything.pxd"), "r", encoding="utf-8"
        ) as f:
            everything_text = f.read()
        with open(os.path.join(package_dir, "types.pxd"), "r", encoding="utf-8") as f:
            types_pxd = f.read()
        with open(os.path.join(package_dir, "types.pyx"), "r", encoding="utf-8") as f:
            types_pyx = f.read()
        with open(
            os.path.join(package_dir, "lat_data.pxd"), "r", encoding="utf-8"
        ) as f:
            lat_data_pxd = f.read()
        with open(
            os.path.join(package_dir, "lat_data.pyx"), "r", encoding="utf-8"
        ) as f:
            lat_data_pyx = f.read()
        self.assertIn("cdef enum class MemType:", everything_text)
        enum_start = everything_text.index("cdef enum class MemType:")
        enum_end = everything_text.index("std_string show(", enum_start)
        enum_body = everything_text[enum_start:enum_end]
        enum_members = [
            line.strip() for line in enum_body.splitlines()[1:] if line.strip()
        ]
        self.assertEqual(
            enum_members, ["Cpu", "Acc", "Both", "Comm", "CommAcc", "SIZE"]
        )
        self.assertNotIn("Uvm", everything_text)
        for method in (
            "Long get_view_count()",
            "void acquire_view()",
            "void release_view()",
            "void assert_no_host_views(",
        ):
            self.assertIn(method, everything_text, method)
        self.assertNotIn("set_mem_type", everything_text)
        self.assertIn("cpdef cqlat_utils.MemType parse_mem_type_name(", types_pxd)
        self.assertIn("cpdef str mem_type_to_name(", types_pxd)
        self.assertIn("cpdef cqlat_utils.MemType parse_mem_type_name(", types_pyx)
        self.assertIn("cpdef str mem_type_to_name(", types_pyx)
        self.assertIn("cc.MemType.CommAcc", types_pyx)
        self.assertNotIn("cdef readonly int view_count", lat_data_pxd)
        self.assertNotIn("cdef readonly int view_count", lat_data_pyx)
        self.assertIn("def view_count(self):", lat_data_pyx)
        self.assertIn("self.xx.get_view_count()", lat_data_pyx)
        self.assertIn("self.xx.acquire_view()", lat_data_pyx)
        self.assertIn("self.xx.release_view()", lat_data_pyx)
        self.assertNotIn("self.view_count += 1", lat_data_pyx)
        self.assertNotIn("self.view_count -= 1", lat_data_pyx)

    def test_memtype_both_cpp_contract(self):
        self.assertTrue(os.path.isfile(CPP_SOURCE), CPP_SOURCE)
        compiler = find_cxx()
        if compiler is None:
            self.skipTest("no C++ compiler available for the Both C++ test")
        include_dir, lib_dir = find_include_and_lib_dirs()
        header = os.path.join(include_dir, "qlat-utils", "handle.h")
        library = os.path.join(lib_dir, "libqlat-utils.so")
        if not os.path.isfile(header):
            self.skipTest(f"qlat-utils C++ headers not available at {header}")
        if not os.path.isfile(library):
            self.skipTest(f"libqlat-utils.so not available at {library}")
        with tempfile.TemporaryDirectory(prefix="qlat-utils-both-cpp-") as tmpdir:
            executable = os.path.join(tmpdir, "memtype-both")
            compile_command = compiler + [
                "-std=c++17",
                "-O0",
                "-fno-strict-aliasing",
                f"-I{include_dir}",
                CPP_SOURCE,
                f"-L{lib_dir}",
                f"-Wl,-rpath,{lib_dir}",
                "-lqlat-utils",
                "-lz",
                "-o",
                executable,
            ]
            compiled = subprocess.run(
                compile_command,
                capture_output=True,
                text=True,
                timeout=240,
            )
            self.assertEqual(
                compiled.returncode,
                0,
                "Both C++ test compilation failed:\n"
                f"command: {compile_command}\n"
                f"stdout:\n{compiled.stdout}\n"
                f"stderr:\n{compiled.stderr}",
            )
            env = os.environ.copy()
            old_ld_path = env.get("LD_LIBRARY_PATH")
            env["LD_LIBRARY_PATH"] = lib_dir + (
                ":" + old_ld_path if old_ld_path else ""
            )
            run_result = subprocess.run(
                [executable],
                capture_output=True,
                text=True,
                timeout=60,
                env=env,
            )
            self.assertEqual(
                run_result.returncode,
                0,
                "Both C++ contract checks failed:\n"
                f"stdout:\n{run_result.stdout}\n"
                f"stderr:\n{run_result.stderr}",
            )
            self.assertIn("Both C++ contract checks passed", run_result.stdout)

if __name__ == "__main__":
    unittest.main()
