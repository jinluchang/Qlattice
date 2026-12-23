"""
Module ``qlat.qcd_utils``
==========================\n
Gauge field helpers that do not call C++ functions directly: gauge field
summaries, Wilson-line path loops, and left-expanded fields.\n
"""

class q:
    from qlat_utils import (
        DataType,
        displayln_info,
        timer_verbose,
    )

    from .field import (
        Field,
    )
    from .geometry import (
        geo_resize,
    )

@q.timer_verbose
def gf_show_info(gf):
    assert gf is not None
    q.displayln_info(
        f"gf_show_info: plaq = {gf.plaq():.16F} ; link_trace = {gf.link_trace():.16F}."
    )

def gf_wilson_lines_no_comm(gf_ext, path_list):
    """
    path_list = [ path_spec, ... ]
    e.g. path_spec = [ mu, mu, nu, -mu-1, -mu-1, ]
    e.g. path_spec = ([ mu, nu, -mu-1, ], [ 2, 1, 2, ],)
    return wlf
    """
    multiplicity = len(path_list)
    geo = q.geo_resize(gf_ext.geo)
    wlf = q.Field(q.DataType.ColorMatrix, geo, multiplicity)
    from .qcd import gf_wilson_line_no_comm
    #
    for m, p in enumerate(path_list):
        if isinstance(p, tuple) and len(p) == 2:
            path, path_n = p
            gf_wilson_line_no_comm(wlf, m, gf_ext, path, path_n)
        else:
            gf_wilson_line_no_comm(wlf, m, gf_ext, p)
    return wlf

def mk_left_expanded_field(gf):
    """
    Return left expanded field.
    Similar to ``set_left_expanded_gauge_field`` in C++
    """
    gf1 = gf.expanded(1, 0)
    gf1.refresh_expanded_1()
    return gf1
