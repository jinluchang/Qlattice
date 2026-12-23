"""
Module ``qlat.contract_field``
===============================\n
Field-level contraction routines for conserved-point HVP tensor components.\n
"""

from qlat_utils import timer

from . import leaf_ops_core
from .field import Field, _wrap_core
from .field_core import FieldCore

@timer
def contract_chvp_16(prop1, prop2):
    if not isinstance(prop1, FieldCore) or not isinstance(prop2, FieldCore):
        raise TypeError(
            "contract_chvp_16: expected two Field propagators, got "
            f"{type(prop1).__name__} and {type(prop2).__name__}"
        )
    return _wrap_core(leaf_ops_core.contract_chvp_16_core(prop1, prop2), Field)
