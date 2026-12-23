"""
Module ``qlat.contract_pion``
==============================\n
Pion two-point correlation function from dense or selected propagators.\n
"""

from qlat_utils import timer

from . import leaf_ops_core
from .field_core import FieldCore, SelectedFieldCore

@timer
def contract_pion_field(prop, tslice):
    if not isinstance(prop, (FieldCore, SelectedFieldCore)):
        raise TypeError(
            "contract_pion_field: expected a Field or SelectedField propagator, "
            f"got {type(prop).__name__}"
        )
    return leaf_ops_core.contract_pion_field_core(prop, int(tslice))
