"""
Module ``qlat.contract_hvp``
=============================\n
Conserved-point HVP contraction on a time slice between two selected propagators.\n
"""

from qlat_utils import timer

from . import leaf_ops_core
from .field_core import SelectedFieldCore

@timer
def contract_chvp3_field(prop1, prop2, tslice):
    if not isinstance(prop1, SelectedFieldCore) or not isinstance(
        prop2, SelectedFieldCore
    ):
        raise TypeError(
            "contract_chvp3_field: expected two SelectedField propagators, "
            f"got {type(prop1).__name__} and {type(prop2).__name__}"
        )
    return leaf_ops_core.contract_chvp3_field_core(prop1, prop2, int(tslice))
