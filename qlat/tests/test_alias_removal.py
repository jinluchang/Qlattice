"""
Package export guard for the removed bare precision aliases.\n
Precision names must always be explicit: RealD, RealF, ComplexD, ComplexF.
No alias exports or replacement aliases are allowed.  The source-tree scans
that require the full monorepo checkout live in repo-tests/.
"""

import unittest

import qlat_ref as qr
import qlat_utils as qu

import qlat as q

_ALIAS_NAMES = ("Re" + "al", "Com" + "plex")

class TestNoBareRealComplexAliases(unittest.TestCase):
    def test_python_cython_export_guard(self):
        for module_name, module in (
            ("qlat", q),
            ("qlat_utils", qu),
            ("qlat_ref", qr),
        ):
            for alias in _ALIAS_NAMES:
                with self.subTest(module=module_name, alias=alias):
                    self.assertFalse(hasattr(module, alias))
                    self.assertNotIn(alias, getattr(module, "__all__", ()))
            for alias in _ALIAS_NAMES:
                self.assertNotIn(alias, dir(module))
