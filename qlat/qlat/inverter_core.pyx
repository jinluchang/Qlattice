# cython: binding=True, embedsignature=True

"""
Private Cython leaf for the domain-wall fermion inverter; public wrappers
live in pure-Python ``qlat.inverter``.
"""

from qlat_utils.all cimport *
from . cimport everything as cc
from .field_core cimport FieldCore as CleanFieldCore
from .fermion_action cimport FermionAction

cdef cc.Field* _fptr(object obj) except NULL:
    if isinstance(obj, CleanFieldCore):
        return <cc.Field*>&((<CleanFieldCore>obj).xx)
    raise TypeError(f"expected a Field, got {type(obj).__name__}")

cdef class InverterDomainWallCore:

    cdef cc.InverterDomainWall xx

    def __cinit__(self):
        self.xx = cc.InverterDomainWall()

    def _setup(self, gf, FermionAction fa):
        if not isinstance(gf, CleanFieldCore):
            raise TypeError(f"expected Field, got {type(gf).__name__}")
        cdef cc.Field* gfp = _fptr(gf)
        cc.setup_inverter(self.xx, gfp[0], fa.xx)

    def _invert(self, prop_sol, prop_src):
        if not isinstance(prop_sol, CleanFieldCore) or not isinstance(
            prop_src, CleanFieldCore
        ):
            raise TypeError("expected Field handles")
        cdef cc.Field* sp = _fptr(prop_sol)
        cdef cc.Field* srcp = _fptr(prop_src)
        cc.invert_prop_dw(sp[0], srcp[0], self.xx)

    def stop_rsd(self):
        return self.xx.stop_rsd()

    def set_stop_rsd(self, stop_rsd):
        cc.py_set_stop_rsd_inverter_domain_wall(self.xx, stop_rsd)

    def max_num_iter(self):
        return self.xx.max_num_iter()

    def set_max_num_iter(self, max_num_iter):
        cc.py_set_max_num_iter_inverter_domain_wall(self.xx, max_num_iter)

    def max_mixed_precision_cycle(self):
        return self.xx.max_mixed_precision_cycle()

    def set_max_mixed_precision_cycle(self, max_mixed_precision_cycle):
        cc.py_set_max_mixed_precision_cycle_inverter_domain_wall(
            self.xx, max_mixed_precision_cycle)
