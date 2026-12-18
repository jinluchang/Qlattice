"""
Module ``qlat_utils.__main__``
==============================\n
Command-line interface entry point for ``python3 -m qlat_utils``.
Dispatches to subcommands for CRC32 hashing, lattice data inspection,
QAR archive management, and other utilities.\n
Documentation: ``docs/qlat-utils/qlat_cli.md``\n
.. note:: Update the documentation when updating this source file.
"""

import runpy
import sys

usage_message = """
Usage:
    python3 -m qlat_utils qlat-utils-config ...
    python3 -m qlat_utils crc32 ...
    python3 -m qlat_utils lat-data-glimpse ...
    python3 -m qlat_utils lat-data-diff ...
    python3 -m qlat_utils pickle-glimpse ...
    python3 -m qlat_utils qar-glimpse ...
    python3 -m qlat_utils qar ...
Notes:
    lat-data-glimpse and lat-data-diff accept `.lat` files (all four
    headers and all six DataType values). Old pickles are not supported;
    regenerate them with an older release. lat-data-diff fails cleanly when
    the two files are inferred to have different dtypes (no implicit
    conversion).
""".strip()

if len(sys.argv) < 2:
    print(usage_message)
    sys.exit()

action = sys.argv[1]
sys.argv = sys.argv[1:]

script_modules = {
    "crc32": "qlat_utils.scripts.crc32",
    "lat-data-glimpse": "qlat_utils.scripts.lat_data_glimpse",
    "lat-data-diff": "qlat_utils.scripts.lat_data_diff",
    "pickle-glimpse": "qlat_utils.scripts.pickle_glimpse",
    "qar-glimpse": "qlat_utils.scripts.qar_glimpse",
    "qar": "qlat_utils.scripts.qar",
}

if action == "qlat-utils-config":
    import qlat_utils_config.__main__  # noqa
elif action in script_modules:
    runpy.run_module(script_modules[action], run_name="__main__", alter_sys=True)
else:
    print(usage_message)
    sys.exit()
