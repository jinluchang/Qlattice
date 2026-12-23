"""
Module ``qlat.wilson_flow_utils``
==================================\n
Wilson flow drivers that do not call C++ functions directly; they compose the
Cython-wrapped flow steps.\n
Documentation: ``docs/qlat/qlat_wilson_flow.md``\n
.. note:: Update the documentation when updating this source file.
"""

class q:
    from qlat_utils import (
        displayln_info,
        get_fname,
        timer,
    )

    from .wilson_flow import (
        gf_energy_density,
        gf_wilson_flow_step,
    )

@q.timer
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
    Evolve `gf` in place by a total Wilson flow time `flow_time`, divided into
    `steps` equal sub-steps. Return the list of energy densities recorded
    after each sub-step.
    `wilson_flow_integrator_type` accepts None (the default, meaning
    "runge-kutta"), "runge-kutta", and "euler"; any other value raises
    ValueError.
    """
    fname = q.get_fname()
    if wilson_flow_integrator_type is not None and wilson_flow_integrator_type not in (
        "runge-kutta",
        "euler",
    ):
        raise ValueError(
            f"{fname}: unknown wilson_flow_integrator_type ="
            f" {wilson_flow_integrator_type!r}; accepted values are"
            " None, 'runge-kutta', and 'euler'"
        )
    epsilon = flow_time / steps
    energy_density_list = []
    for i in range(steps):
        gf.assign(
            q.gf_wilson_flow_step(
                gf,
                epsilon,
                c1=c1,
                wilson_flow_integrator_type=wilson_flow_integrator_type,
            )
        )
        t = (i + 1) * epsilon + existing_flow_time
        energy_density = q.gf_energy_density(gf)
        energy_density_list.append(energy_density)
        q.displayln_info(
            f"{fname}: t={t} ; E={energy_density} ; t^2 E={t * t * energy_density}"
        )
    return energy_density_list
