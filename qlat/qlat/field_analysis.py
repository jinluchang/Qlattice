"""
Module ``qlat.field_analysis``
==============================\n
Field analysis utilities: smearing, sphere summation, momentum-space
convolution, and Fourier-transform-based operations on lattice fields.\n
Documentation: ``docs/qlat/qlat_field_analysis.md``\n
.. note:: Update the documentation when updating this source file.
"""

import numpy as np

class q:
    from qlat_utils import (
        Coordinate,
        ElemTypeComplexD,
        ElemTypeRealD,
        cache_call,
        get_fname,
        set_zero,
        timer,
        timer_verbose,
    )

    from .c import (
        Geometry,
        mk_fft,
    )
    from .field_base import FieldBase
    from .field_types import Field

@q.timer
def mk_shift_xg_idx_arr(total_site, xg_shift, geo=None):
    """
    Return the local index array that maps every site to its periodic
    neighbor shifted by ``xg_shift``.
    #
    ``total_site`` and ``xg_shift`` should be tuples of ints.
    #
    When ``geo`` is None, the run's global geometry is used (historical
    behavior). When ``geo`` is given, the result is expressed in ``geo``'s
    local index order, so it also works for a rank-local geometry under MPI;
    every shifted coordinate must be local to ``geo``.
    """
    total_site = tuple(int(x) for x in total_site)
    xg_shift = tuple(int(x) for x in xg_shift)
    if geo is None:
        geo_key = None
    else:
        geo_key = (
            geo.coor_node.to_tuple(),
            geo.size_node.to_tuple(),
            geo.node_site.to_tuple(),
            geo.eo,
        )
    return _mk_shift_xg_idx_arr(total_site, xg_shift, geo_key)

@q.cache_call(maxsize=16)
@q.timer
def _mk_shift_xg_idx_arr(total_site, xg_shift, geo_key):
    """
    Implementation of `mk_shift_xg_idx_arr`.
    ``geo_key`` is a JSON-serializable description of the geometry (or None
    for the run's global geometry), so the cached result can never be reused
    for a different geometry.
    """
    fname = q.get_fname()
    total_site = np.array(total_site, dtype=np.int32)
    xg_shift = np.array(xg_shift, dtype=np.int32)
    if geo_key is None:
        geo = q.Geometry(q.Coordinate(total_site))
        total_volume = np.prod(total_site)
        xg_idx_arr = np.arange(total_volume).reshape(tuple(reversed(total_site))).T
        xg_arr = geo.xg_arr()
        xg_arr = (xg_arr + xg_shift) % total_site
        return xg_idx_arr[tuple(xg_arr.T)]
    coor_node = np.array(geo_key[0], dtype=np.int32)
    size_node = np.array(geo_key[1], dtype=np.int32)
    node_site = np.array(geo_key[2], dtype=np.int32)
    if geo_key[3] != 0:
        raise Exception(
            f"{fname}: eo geometry (eo = {geo_key[3]}) is not supported; "
            f"use `field_smear_step`"
        )
    geo = q.Geometry(
        q.Coordinate(geo_key[0]),
        q.Coordinate(geo_key[1]),
        q.Coordinate(geo_key[2]),
    )
    total_site = node_site * size_node
    xg_arr = geo.xg_arr()
    xg_shifted_arr = (xg_arr + xg_shift) % total_site
    xl_arr = xg_shifted_arr - coor_node * node_site
    if not np.all((xl_arr >= 0) & (xl_arr < node_site)):
        raise Exception(
            f"{fname}: `field_smear_step_local` requires every shifted site "
            f"to be local to the field geometry; shift {tuple(int(x) for x in xg_shift)} "
            f"leaves the local volume of geo = {geo.show()}. Use `field_smear_step` "
            f"(MPI-capable) instead"
        )
    local_index_arr = (
        np.arange(np.prod(node_site)).reshape(tuple(reversed(node_site.tolist()))).T
    )
    return local_index_arr[tuple(xl_arr.T)]

@q.timer
def field_smear_step_local(field, coef, num_step=1):
    """
    Only work without comm.
    Requires a rank-local geometry (``geo.num_node == 1``), e.g. a replicated
    lattice; for a distributed field use `field_smear_step` (the MPI-capable
    sibling) instead.
    Not very efficient
    """
    fname = q.get_fname()
    if num_step == 0:
        return field.copy()
    geo = field.geo
    if geo.num_node != 1:
        raise Exception(
            f"{fname}: requires a rank-local geometry (geo.num_node == 1), "
            f"got geo = {geo.show()}; use `field_smear_step` (MPI-capable) instead"
        )
    if geo.eo != 0:
        raise Exception(
            f"{fname}: eo geometry (geo.eo = {geo.eo}) is not supported; "
            f"use `field_smear_step`"
        )
    total_site = geo.total_site
    xg_shift_list = [
        [0, 0, 0, 1],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, -1],
        [0, 0, -1, 0],
        [0, -1, 0, 0],
        [-1, 0, 0, 0],
    ]
    n_dirs = len(xg_shift_list)
    xg_idx_arr_list = [
        mk_shift_xg_idx_arr(tuple(total_site), tuple(xg_shift), geo)
        for xg_shift in xg_shift_list
    ]
    new_field = field.copy()
    coef_dir = coef / n_dirs / (1.0 - coef)
    for k in range(num_step):
        for xg_idx_arr in xg_idx_arr_list:
            new_field[:] += coef_dir * field[xg_idx_arr]
        new_field *= 1.0 - coef
    return new_field

@q.timer
def field_smear_step(field, coef, num_step=1):
    """
    Smear a density field
    Different from smearing the gauge field and measure the density.
    """
    if num_step == 0:
        return field.copy()
    xg_shift_list = [
        [0, 0, 0, 1],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, -1],
        [0, 0, -1, 0],
        [0, -1, 0, 0],
        [-1, 0, 0, 0],
    ]
    xg_shift_list = [q.Coordinate(xg) for xg in xg_shift_list]
    n_dirs = len(xg_shift_list)
    coef_dir = coef / n_dirs / (1.0 - coef)
    new_field = field.copy()
    for k in range(num_step):
        new_field *= 1 / coef_dir
        for xg_shift in xg_shift_list:
            field.shift(xg_shift)
            new_field += field.shift(xg_shift)
        new_field *= coef_dir * (1.0 - coef)
    return new_field

@q.cache_call(maxsize=128)
@q.timer_verbose
def mk_field_smear_mom_kernel(total_site, radius):
    r"""
    return f
    ``radius`` is the smear radius in lattice unit.
    ``f.ctype is q.ElemTypeRealD and isinstance(f, q.FieldBase)``
    ``isinstance(total_site, tuple)``
    ``f.total_site == q.Coordinate(total_site)``
    #
    f[:] == $G$
    #
    """
    assert isinstance(total_site, tuple)
    total_site = q.Coordinate(total_site)
    geo = q.Geometry(total_site)
    f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
    xg_arr = geo.xg_arr
    q.set_zero(f)
    total_site_arr = total_site.to_numpy()
    xg_arr = geo.xg_arr()
    assert f[:, 0].shape == xg_arr[:, 0].shape
    if radius == np.inf:
        sel = True
        for i in range(4):
            sel = sel & (xg_arr[:, i] == 0)
        f[sel] = 1
    else:
        gg_arr = (2 * np.pi / total_site_arr / 2) * xg_arr[:, :]
        gg_arr = np.sum(np.sin(gg_arr) ** 2, axis=-1)
        gg_arr = (2 / 4 * radius**2) * gg_arr
        gg_arr = np.exp(-gg_arr)
        f[:] = gg_arr[:, None]
    return f

@q.cache_call(maxsize=128)
@q.timer_verbose
def mk_field_smear_mom_kernel_spatial(total_site, radius):
    r"""
    return f
    ``radius`` is the smear radius in lattice unit.
    ``f.ctype is q.ElemTypeRealD and isinstance(f, q.FieldBase)``
    ``isinstance(total_site, tuple)``
    ``f.total_site == q.Coordinate(total_site)``
    #
    f[:] == $G$
    #
    \begin{aligned}
    G(\sigma, k) =
    \exp
    \Big(
    - \frac{2\sigma^2}{3} \sum_i \sin^2\big(\frac{k_i}{2}\big)
    \Big)
    \end{aligned}
    where k[i] = 2 pi * n[i] / total_site[i]
    """
    assert isinstance(total_site, tuple)
    total_site = q.Coordinate(total_site)
    geo = q.Geometry(total_site)
    f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
    q.set_zero(f)
    total_site_arr = total_site.to_numpy()
    xg_arr = geo.xg_arr()
    if radius == np.inf:
        sel = True
        for i in range(3):
            sel = sel & (xg_arr[:, i] == 0)
        f[sel] = 1
    else:
        gg_arr = (2 * np.pi / total_site_arr[:3] / 2) * xg_arr[:, :3]
        gg_arr = np.sum(np.sin(gg_arr) ** 2, axis=-1)
        gg_arr = (2 / 3 * radius**2) * gg_arr
        gg_arr = np.exp(-gg_arr)
        f[:] = gg_arr[:, None]
    return f

@q.cache_call(maxsize=128)
@q.timer_verbose
def mk_sphere_sum_mom_kernel(total_site, radius, is_only_spatial):
    r"""
    return f
    ``radius`` is the smear radius in lattice unit.
    ``f.ctype is q.ElemTypeRealD and isinstance(f, q.FieldBase)``
    ``isinstance(total_site, tuple)``
    ``f.total_site == q.Coordinate(total_site)``
    #
    f[:] == $G$
    #
    """
    assert isinstance(total_site, tuple)
    total_site = q.Coordinate(total_site)
    geo = q.Geometry(total_site)
    f = q.Field(dtype=q.ElemTypeComplexD, geo=geo, multiplicity=1)
    q.set_zero(f)
    total_site_arr = total_site.to_numpy()
    if radius == np.inf:
        f[:] = 1
    else:
        if is_only_spatial:
            n_dim = 3
        else:
            n_dim = 4
        xg_arr = geo.xg_arr()
        assert f[:, 0].shape == xg_arr[:, 0].shape
        xg_rel_arr = np.empty_like(xg_arr)
        for mu in range(4):
            xg_rel_arr[:, mu] = np.where(
                xg_arr[:, mu] <= total_site_arr[mu] // 2,
                xg_arr[:, mu],
                xg_arr[:, mu] - total_site_arr[mu],
            )
        dis_sqr_arr = 0
        for mu in range(n_dim):
            dis_sqr_arr += xg_rel_arr[:, mu] ** 2
        sel = dis_sqr_arr < radius**2
        f[sel] = 1
    mode_fft = 1
    fft_f = q.mk_fft(
        True, is_normalizing=False, is_only_spatial=is_only_spatial, mode_fft=mode_fft
    )
    f_f = fft_f * f
    f = q.Field(dtype=q.ElemTypeRealD, geo=geo, multiplicity=1)
    f[:] = f_f[:].real
    return f

@q.timer
def sphere_sum_field(field, radius, *, is_only_spatial=False):
    r"""
    return sphere_summed_field
    field must at least be complex type.
    #
    $$
    \begin{aligned}
    f_\text{sphere-summed}(x)
    \approx
    \sum_{y} \theta(|x-y| < r) f(y)
    \end{aligned}
    $$
    """
    total_site = field.geo.total_site
    fk = mk_sphere_sum_mom_kernel(total_site.to_tuple(), radius, is_only_spatial)
    fft1 = q.mk_fft(True, is_only_spatial=is_only_spatial, is_normalizing=True)
    fft2 = q.mk_fft(False, is_only_spatial=is_only_spatial, is_normalizing=True)
    summed_field = field.copy()
    ftmp = fft1 * field
    ftmp *= fk
    ftmp = fft2 * ftmp
    summed_field @= ftmp
    return summed_field

@q.timer
def field_smear(field, radius, num_step=1, *, spatial_only=False):
    r"""
    return smeared_field
    field must at least be complex type.
    #
    Apply the Gaussian smearing kernel ``num_step`` times (in sequence, not
    with a rescaled radius).
    #
    $$
    \begin{aligned}
    f_\text{smear}(x)
    \approx
    \frac{
    \sum_y f(y) \exp( - (x - y)^2 / (2 r^2) )
    }{
    \sum_y \exp( - y^2 / (2 r^2) )
    }
    \end{aligned}
    $$
    """
    total_site = field.geo.total_site
    if spatial_only:
        fk = mk_field_smear_mom_kernel_spatial(total_site.to_tuple(), radius)
    else:
        fk = mk_field_smear_mom_kernel(total_site.to_tuple(), radius)
    fft1 = q.mk_fft(True, is_only_spatial=spatial_only, is_normalizing=True)
    fft2 = q.mk_fft(False, is_only_spatial=spatial_only, is_normalizing=True)
    smeared_field = field.copy()
    for step in range(num_step):
        ftmp = fft1 * smeared_field
        ftmp *= fk
        ftmp = fft2 * ftmp
        smeared_field @= ftmp
    return smeared_field

@q.timer
def field_convolution(f1, f2, idx1=None, idx2=None, *, is_only_spatial=False):
    r"""
    return ff
    where
    ff[xg_rel] = \sum_{xg} f2[xg + xg_rel, idx2] * f1[xg, idx1]
    #
    f1.ctype is q.ElemTypeComplexD
    f1.ctype is q.ElemTypeComplexD
    len(idx1) == len(idx2)
    """
    assert isinstance(f1, q.FieldBase)
    assert isinstance(f2, q.FieldBase)
    assert f1.ctype is q.ElemTypeComplexD
    assert f2.ctype is q.ElemTypeComplexD
    geo = f1.geo
    assert geo.total_site == f2.geo.total_site
    if idx1 is None and idx2 is None:
        assert f1.multiplicity == f2.multiplicity
        idx1 = np.arange(f1.multiplicity, dtype=np.int32)
        idx2 = np.arange(f2.multiplicity, dtype=np.int32)
    assert len(idx1) == len(idx2)
    assert np.all(idx1 < f1.multiplicity)
    assert np.all(idx2 < f2.multiplicity)
    mode_fft = 1
    fft_f = q.mk_fft(
        True, is_normalizing=False, is_only_spatial=is_only_spatial, mode_fft=mode_fft
    )
    fft_b = q.mk_fft(
        False, is_normalizing=False, is_only_spatial=is_only_spatial, mode_fft=mode_fft
    )
    f_f2 = fft_f * f2
    f_f1 = fft_b * f1
    f_ff = q.Field(dtype=q.ElemTypeComplexD, geo=geo, multiplicity=len(idx1))
    f_ff[:] = f_f2[:, idx2] * f_f1[:, idx1]
    if is_only_spatial:
        f_ff *= geo.total_site[3] / geo.total_volume
    else:
        f_ff *= 1.0 / geo.total_volume
    ff = fft_b * f_ff
    assert ff.multiplicity == len(idx1)
    return ff
