"""
Module ``qlat.inverter``
=========================\n
Public fermion-matrix inverter framework over the private
``qlat.inverter_core`` leaf.  The other inverter classes
(``InverterDwfFreeField``, ``InverterGaugeTransform``, ``EigSystem``) are pure
Python and live in ``qlat.inverter_utils``.
"""

from qlat_utils import TimerNone, mk_cache

from .inverter_core import InverterDomainWallCore
from .propagator import Prop

__all__ = [
    "Inverter",
    "InverterDomainWall",
    "cache_inv",
]

cache_inv = mk_cache("inv")

class Inverter:
    """Base class for lattice inverter objects."""

class InverterDomainWall(Inverter):
    """Domain-wall fermion inverter built from a gauge field and action."""

    def __init__(self, *, gf, fa, qtimer=TimerNone()):
        if not isinstance(qtimer, (TimerNone,)):
            from qlat_utils import Timer
            #
            if not isinstance(qtimer, Timer):
                raise TypeError("qtimer must be a Timer or TimerNone")
        self._core = InverterDomainWallCore()
        self._core._setup(gf, fa)
        self.timer = qtimer

    def __mul__(self, prop_src):
        """
        prop_src: Prop or [ Prop, ... ]
        """
        if isinstance(prop_src, Prop):
            self.timer.start()
            prop_sol = Prop()
            self._core._invert(prop_sol, prop_src)
            self.timer.stop()
            return prop_sol
        if isinstance(prop_src, list):
            return [self * p for p in prop_src]
        raise Exception("InverterDomainWall")

    def stop_rsd(self):
        return self._core.stop_rsd()

    def set_stop_rsd(self, stop_rsd):
        return self._core.set_stop_rsd(stop_rsd)

    def max_num_iter(self):
        return self._core.max_num_iter()

    def set_max_num_iter(self, max_num_iter):
        return self._core.set_max_num_iter(max_num_iter)

    def max_mixed_precision_cycle(self):
        return self._core.max_mixed_precision_cycle()

    def set_max_mixed_precision_cycle(self, max_mixed_precision_cycle):
        return self._core.set_max_mixed_precision_cycle(max_mixed_precision_cycle)
