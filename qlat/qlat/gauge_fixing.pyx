# cython: binding=True, embedsignature=True

"""
Module ``qlat.gauge_fixing``
============================\n
Plain local steepest-descent **Landau** and **Coulomb** gauge fixing on a
distributed ``GaugeField`` (``Field<ColorMatrix>``): no Fourier acceleration
and no FFT.\n
The gauge functional is\n
    F = sum_{x, mu in dirs} Re Tr U_mu(x) / (V * len(dirs) * 3)\n
and the local update of one Jacobi sweep is ``g(x) = exp(alpha * D(x))`` with
``D(x)`` the anti-hermitian traceless part of the staple-sum matrix
``K(x) = sum_{mu in dirs} (U_mu(x) + U_mu(x-mu)^dagger)``, followed by\n
    U_mu(x) -> g(x) U_mu(x) g(x+mu)^dagger.\n
The fix functions do **not** modify the input ``GaugeField``; they return the
accumulated gauge transformation ``gt`` (with ``gt * gf`` the gauge-fixed
field) together with the convergence-history dictionary.  ``gt`` is not unique:
it depends on the convergence path and is defined only up to the residual
stabiliser of the fixed field.\n
The iteration stops when the RMS divergence ``theta`` is at most ``eps`` or
after ``max_iter`` sweeps.\n
The local update of a sweep is unchanged by ``check_every``: it uses only the
local gradient ``D(x)`` and needs no global reduction.  ``check_every`` throttles
the *check* of a sweep, i.e. the single fused global reduction that produces the
functional and the divergence, the ``functional_list``/``divergence_list``
entries, and the convergence test.  A sweep is checked when
``n_iter % check_every == 0`` or when it is the last allowed sweep
(``n_iter == max_iter``).  ``check_every=1`` checks every sweep, which is the
historical behaviour; the default ``10`` reduces the number of global reductions
per fixing by up to a factor of ``10``, at the price of detecting convergence up
to ``check_every - 1`` sweeps late.  The gauge-fixed field is bit-identical for
every ``check_every`` as long as the run performs the same number of sweeps.\n
Documentation: ``docs/qlat/qlat_gauge_fixing.md``\n
.. note:: Update the documentation when updating this source file.
"""

from qlat_utils.all cimport *
from .qcd cimport GaugeField, GaugeTransform

### -------------------------------------------------------------------

cdef dict _get_info_dict(GaugeFixingInfo info, str gauge_name):
    return {
        "gauge": gauge_name,
        "converged": info.converged == True,
        "n_iter": int(info.n_iter),
        "max_iter": int(info.max_iter),
        "eps": float(info.eps),
        "alpha": float(info.alpha),
        "functional": float(info.functional),
        "divergence": float(info.divergence),
        "functional_list": [float(x) for x in info.functional_list],
        "divergence_list": [float(x) for x in info.divergence_list],
    }

### -------------------------------------------------------------------

cdef void _check_check_every(Int check_every) except *:
    if check_every < 1:
        raise ValueError(
            f"qlat: check_every must be at least 1: {check_every}"
        )

### -------------------------------------------------------------------

def fix_gauge(
    GaugeField gf,
    dirs,
    Int max_iter=10000,
    RealD eps=1.0e-10,
    RealD alpha=0.1,
    Bool verbose=False,
    Int check_every=10,
):
    """
    Plain local steepest-descent gauge fixing with the link directions
    ``dirs``.\n
    Does not modify ``gf``.  Returns ``(gt, info)`` where ``gt`` is a
    :class:`~qlat.qcd.GaugeTransform` such that ``gt * gf`` is the gauge-fixed
    field, and ``info`` is a dictionary with the convergence history:
    ``gauge``, ``converged``, ``n_iter``, ``max_iter``, ``eps``, ``alpha``,
    ``functional``, ``divergence``, ``functional_list`` and
    ``divergence_list``.\n
    ``check_every`` is the cadence of the checked sweeps: the functional, the
    divergence, the history entries and the convergence test are only produced
    on sweeps with ``n_iter % check_every == 0`` and on the last allowed sweep.
    The gauge updates themselves are never skipped, so the fixed field does not
    depend on ``check_every``; only the number of global reductions (one per
    check instead of one per sweep) and the detection delay of convergence (up
    to ``check_every - 1`` sweeps) do.  ``check_every=1`` checks every sweep
    (the historical behaviour); the default is ``10``.  The
    ``functional_list``/``divergence_list`` entries therefore count checks, not
    sweeps.\n
    ``gt`` is not unique: it depends on the convergence path and is defined
    only up to the residual stabiliser of the fixed field.
    """
    _check_check_every(check_every)
    cdef std_vector[Int] c_dirs
    for mu in dirs:
        c_dirs.push_back(mu)
    cdef GaugeTransform gt = GaugeTransform()
    cdef GaugeFixingInfo info = gf_fix_gauge(
        gt.xxx().val(), gf.xxx().val(), c_dirs, max_iter, eps, alpha, verbose, check_every
    )
    return gt, _get_info_dict(info, "custom")

def fix_landau_gauge(
    GaugeField gf,
    Int max_iter=10000,
    RealD eps=1.0e-10,
    RealD alpha=0.1,
    Bool verbose=False,
    Int check_every=10,
):
    """
    Plain local steepest-descent Landau gauge fixing.\n
    Maximizes the normalized functional summed over all four directions.  Does
    not modify ``gf``; returns ``(gt, info)`` with ``gt * gf`` the fixed field.
    The iteration stops when the RMS divergence is at most ``eps`` or after
    ``max_iter`` sweeps.  ``info`` is the convergence-history dictionary.\n
    ``check_every`` is the cadence of the checked sweeps: the functional, the
    divergence, the history entries and the convergence test are only produced
    on sweeps with ``n_iter % check_every == 0`` and on the last allowed sweep.
    The gauge updates themselves are never skipped, so the fixed field does not
    depend on ``check_every``; only the number of global reductions (one per
    check instead of one per sweep) and the detection delay of convergence (up
    to ``check_every - 1`` sweeps) do.  ``check_every=1`` checks every sweep
    (the historical behaviour); the default is ``10``.  The
    ``functional_list``/``divergence_list`` entries therefore count checks, not
    sweeps.\n
    ``gt`` is not unique: it depends on the convergence path and is defined
    only up to the residual stabiliser of the fixed field.
    """
    _check_check_every(check_every)
    cdef GaugeTransform gt = GaugeTransform()
    cdef GaugeFixingInfo info = gf_fix_landau_gauge(
        gt.xxx().val(), gf.xxx().val(), max_iter, eps, alpha, verbose, check_every
    )
    return gt, _get_info_dict(info, "landau")

def fix_coulomb_gauge(
    GaugeField gf,
    Int max_iter=10000,
    RealD eps=1.0e-10,
    RealD alpha=0.1,
    Bool verbose=False,
    Int check_every=10,
):
    """
    Plain local steepest-descent Coulomb gauge fixing.\n
    Maximizes the normalized functional summed over the spatial directions
    ``(0, 1, 2)`` (component 3 is time), which splits into independent 3D
    Landau fixings per time slice; the resulting gauge transformation is
    still applied to all four link directions.  Does not modify ``gf``;
    returns ``(gt, info)`` with ``gt * gf`` the fixed field.  The iteration
    stops when the RMS divergence is at most ``eps`` or after ``max_iter``
    sweeps.  ``info`` is the convergence-history dictionary.\n
    ``check_every`` is the cadence of the checked sweeps: the functional, the
    divergence, the history entries and the convergence test are only produced
    on sweeps with ``n_iter % check_every == 0`` and on the last allowed sweep.
    The gauge updates themselves are never skipped, so the fixed field does not
    depend on ``check_every``; only the number of global reductions (one per
    check instead of one per sweep) and the detection delay of convergence (up
    to ``check_every - 1`` sweeps) do.  ``check_every=1`` checks every sweep
    (the historical behaviour); the default is ``10``.  The
    ``functional_list``/``divergence_list`` entries therefore count checks, not
    sweeps.\n
    ``gt`` is not unique: it depends on the convergence path and is defined
    only up to the residual stabiliser of the fixed field.
    """
    _check_check_every(check_every)
    cdef GaugeTransform gt = GaugeTransform()
    cdef GaugeFixingInfo info = gf_fix_coulomb_gauge(
        gt.xxx().val(), gf.xxx().val(), max_iter, eps, alpha, verbose, check_every
    )
    return gt, _get_info_dict(info, "coulomb")

def get_gauge_functional(GaugeField gf, dirs):
    """
    Return the normalized gauge functional
    ``sum_{x, mu in dirs} Re Tr U_mu(x) / (V * len(dirs) * 3)``.
    """
    cdef std_vector[Int] c_dirs
    for mu in dirs:
        c_dirs.push_back(mu)
    return gf_gauge_functional(gf.xxx().val(), c_dirs)

def get_gauge_divergence(GaugeField gf, dirs):
    """
    Return the RMS lattice divergence ``theta`` of the gauge field for the
    link directions ``dirs``; it vanishes exactly in the fixed gauge.
    """
    cdef std_vector[Int] c_dirs
    for mu in dirs:
        c_dirs.push_back(mu)
    return gf_gauge_divergence(gf.xxx().val(), c_dirs)

def get_unitarity_error(gf):
    """
    Return the maximal ``|U U^dagger - 1|`` matrix element of the field.\n
    ``gf`` is a :class:`~qlat.qcd.GaugeField` (the maximal deviation is taken
    over all sites and all ``4`` link directions) or a
    :class:`~qlat.qcd.GaugeTransform` (over all sites; a gauge transformation
    holds one matrix per site).  The operation is the same for both: it only
    needs a field of ``ColorMatrix`` elements.\n
    Any other type (a ``GaugeMomentum``, a raw array, a plain list, ...) is
    rejected with ``TypeError``: the check is defined on gauge fields and gauge
    transformations, and silently accepting an arbitrary matrix field would
    hide a type error at the call site.
    """
    if isinstance(gf, GaugeField):
        return gf_gauge_unitarity_error((<GaugeField>gf).xxx().val())
    if isinstance(gf, GaugeTransform):
        return gf_gauge_unitarity_error((<GaugeTransform>gf).xxx().val())
    raise TypeError(
        "get_unitarity_error: expected a GaugeField or a GaugeTransform, got "
        + type(gf).__name__
    )
