"""
Module ``qlat_ref.wilson_flow_utils``
=====================================\n
The Wilson flow driver that composes the flow steps of
:mod:`qlat_ref.wilson_flow`; it mirrors ``qlat.wilson_flow_utils``.\n
Documentation: ``docs/qlat-ref/qlat_wilson_flow.md``\n
.. note:: Update the documentation when updating this source file.\n
Mutation semantics
------------------\n
:func:`gf_wilson_flow` mutates its input **in place** (a
:class:`qlat_ref.field.GaugeField` or a plain NumPy link array) and returns
the list of energy densities recorded after each sub-step, exactly like
qlat's driver.\n
Logging
-------\n
qlat prints one ``displayln_info`` line per sub-step.  The reference is
silent by default and prints the same line when
``qlat_ref.hmc_utils._VERBOSE`` is set; it is a logging switch only, no value
depends on it.\n
Input types
-----------\n
``gf`` may be a :class:`qlat_ref.field.GaugeField` **or** a plain NumPy link
field of shape ``(4, L0, L1, L2, L3, NC, NC)`` (the documented input-type
extension over qlat).
"""

import numpy as np

from .field import GaugeField
from .hmc import _set_lattice
from .hmc_utils import _displayln_info
from .observables import get_link_array
from .wilson_flow import (
    _check_integrator_type,
    _get_energy_density,
    _get_flow_step_array,
)

### -------------------------------------------------------------------

def _set_flow_field(gf, U):
    """Write the evolved link array ``U`` back into the input field (helper)."""
    if isinstance(gf, GaugeField):
        _set_lattice(gf, U)
        return
    arr = np.asarray(gf)
    if arr.shape != U.shape:
        raise ValueError(
            f"qlat_ref: gf_wilson_flow cannot write back shape {U.shape} into"
            f" the input array of shape {arr.shape}"
        )
    arr[...] = U

### -------------------------------------------------------------------

def gf_wilson_flow(
    gf,
    flow_time,
    steps,
    *,
    c1=0.0,
    existing_flow_time=0.0,
    wilson_flow_integrator_type=None,
):
    """
    Evolve ``gf`` in place by a total Wilson flow time ``flow_time``.\n
    The time is divided into ``steps`` equal sub-steps, each one a
    :func:`qlat_ref.wilson_flow.gf_wilson_flow_step`; after every sub-step the
    energy density is measured and the list of those floats is returned (the
    value of step ``i`` is the energy density after ``(i + 1) * epsilon``
    flow time, with ``epsilon = flow_time / steps``).\n
    The input field is updated **in place** and is a
    :class:`qlat_ref.field.GaugeField` or a plain NumPy
    ``(4, L0, L1, L2, L3, NC, NC)`` array.  ``existing_flow_time`` only shifts
    the time label used for logging (the flow starts from the field as given).
    ``wilson_flow_integrator_type`` accepts ``None`` (the default, meaning
    ``"runge-kutta"``), ``"runge-kutta"`` and ``"euler"``; any other value
    raises ``ValueError`` at entry, even when ``steps == 0``.\n
    .. note:: qlat's driver prints one line per sub-step; the reference is
       silent by default (set ``qlat_ref.hmc_utils._VERBOSE = True`` for the
       same lines).  It is a logging switch only.
    """
    integrator_type = _check_integrator_type(
        wilson_flow_integrator_type, "gf_wilson_flow"
    )
    epsilon = flow_time / steps
    U = np.array(get_link_array(gf), dtype=np.complex128, copy=True)
    energy_density_list = []
    for i in range(steps):
        U = _get_flow_step_array(U, epsilon, c1, integrator_type)
        t = (i + 1) * epsilon + existing_flow_time
        energy_density = _get_energy_density(U)
        energy_density_list.append(energy_density)
        _displayln_info(
            f"gf_wilson_flow: t={t} ; E={energy_density} ;"
            f" t^2 E={t * t * energy_density}"
        )
    _set_flow_field(gf, U)
    return energy_density_list
