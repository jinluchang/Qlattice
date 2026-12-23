"""
Module ``qlat.qcd``
===================\n
Public pure-Python gauge-field and gauge-transformation wrappers over the
private typed field cores.
"""

from qlat_utils import DataType, displayln_info

from .field import Field, _wrap_core
from .field_core import FieldCore
from .geometry import geo_resize

def _require_color_matrix_field(obj, name="field", multiplicity=None):
    if not isinstance(obj, FieldCore):
        raise TypeError(f"{name}: expected a Field, got {type(obj).__name__}")
    if obj.dtype is not DataType.ColorMatrix:
        raise TypeError(f"{name}: expected ColorMatrix Field, got {obj.dtype.to_str()}")
    if multiplicity is not None and obj.multiplicity != multiplicity:
        raise ValueError(
            f"{name}: expected multiplicity {multiplicity}, got {obj.multiplicity}"
        )
    return obj

class GaugeField(Field):
    """Gauge field: ColorMatrix elements, four directions per site."""

    def __init__(self, geo=None, multiplicity=4):
        if not isinstance(multiplicity, int):
            raise TypeError(
                f"GaugeField: multiplicity must be an int, got {type(multiplicity).__name__}"
            )
        if multiplicity != 4:
            raise ValueError(f"GaugeField: multiplicity must be 4, got {multiplicity}")
        super().__init__(DataType.ColorMatrix, geo, 4)

    def set_rand(self, rng, sigma=0.5, n_step=1):
        self._set_g_rand_core(rng, sigma, n_step)

    def unitarize(self):
        self._unitarize_core()

    def su_projection(self, tolerance=1.0e-8):
        self._su_projection_core(tolerance)

    def plaq(self):
        return self._avg_plaq_core()

    def link_trace(self):
        return self._avg_link_trace_core()

    def twist_boundary_at_boundary(self, lmom=-0.5, mu=3):
        self._twist_boundary_at_boundary_core(lmom, mu)

    def save(self, path):
        """Save in the standard NERSC ``4D_SU3_GAUGE`` format."""
        return self._save_gauge_field_core(path)

    def load(self, path):
        """Load in the standard NERSC ``4D_SU3_GAUGE`` format."""
        return self._load_gauge_field_core(path)

    def save_nersc(self, path):
        """Save in the standard NERSC ``4D_SU3_GAUGE`` format."""
        return self.save(path)

    def load_nersc(self, path):
        """Load in the standard NERSC ``4D_SU3_GAUGE`` format."""
        return self.load(path)

    def show_info(self):
        displayln_info(
            f"gf_show_info: plaq = {self.plaq():.16F} ; "
            f"link_trace = {self.link_trace():.16F}."
        )

class GaugeTransform(Field):
    """Gauge transformation: one ColorMatrix per site."""

    def __init__(self, geo=None, multiplicity=1):
        if not isinstance(multiplicity, int):
            raise TypeError(
                "GaugeTransform: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity != 1:
            raise ValueError(
                f"GaugeTransform: multiplicity must be 1, got {multiplicity}"
            )
        super().__init__(DataType.ColorMatrix, geo, 1)

    def set_rand(self, rng, sigma=0.5, n_step=1):
        self._set_g_rand_core(rng, sigma, n_step)

    def unitarize(self):
        self._unitarize_core()

    def inv(self):
        out = GaugeTransform()
        out._adopt_core(self._gt_invert_core())
        return out

    def __mul__(self, other):
        if isinstance(other, GaugeTransform):
            out = GaugeTransform()
            out._adopt_core(self._gt_compose_core(other))
            return out
        if isinstance(other, GaugeField):
            out = GaugeField()
            out._adopt_core(self._gf_apply_core(other, False))
            return out
        from .hmc import GaugeMomentum, gm_apply_gauge_transformation
        #
        if isinstance(other, GaugeMomentum):
            return gm_apply_gauge_transformation(other, self)
        from .propagator import FermionField4d, Prop, PselProp, SelProp
        #
        if isinstance(other, (Prop, FermionField4d)):
            out = type(other)()
            out._adopt_core(other._gt_apply_field_core(self))
            return out
        if isinstance(other, SelProp):
            out = SelProp()
            out._adopt_core(other._gt_apply_sfield_core(self))
            return out
        if isinstance(other, PselProp):
            out = PselProp()
            out._adopt_core(other._gt_apply_spoints_core(self))
            return out
        if isinstance(other, (list, tuple)):
            return [self * item for item in other]
        return NotImplemented

    def save(
        self,
        path,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
        skip_if_exists=False,
    ):
        """Save with qlat's generic local/archive field format."""
        return Field.save(
            self,
            path,
            field_name=field_name,
            precision=precision,
            endian=endian,
            new_size_node=new_size_node,
            skip_if_exists=skip_if_exists,
        )

    def load(
        self,
        path,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
    ):
        """Load with qlat's generic local/archive field format."""
        return Field.load(
            self,
            path,
            field_name=field_name,
            precision=precision,
            endian=endian,
            new_size_node=new_size_node,
        )

    def save_cps(self, path):
        """Save in the CPS gauge-transformation format."""
        return self._save_gauge_transform_cps_core(path)

    def load_cps(self, path):
        """Load a CPS gauge-transformation file."""
        return self._load_gauge_transform_cps_core(path)

def save_gauge_transform_cps(gt, path):
    """Save a GaugeTransform with the format used in CPS."""
    return gt.save_cps(path)

def load_gauge_transform_cps(gt, path):
    """Load a GaugeTransform with the format used in CPS."""
    return gt.load_cps(path)

def gf_avg_plaq(gf):
    """Return the average plaquette of a GaugeField."""
    _require_color_matrix_field(gf)
    return float(gf._avg_plaq_core())

def gf_avg_spatial_plaq(gf):
    """Return the average spatial plaquette of a GaugeField."""
    _require_color_matrix_field(gf)
    return float(gf._avg_spatial_plaq_core())

def gf_avg_link_trace(gf):
    """Return the average link trace of a GaugeField."""
    _require_color_matrix_field(gf)
    return float(gf._avg_link_trace_core())

def gf_plaq_field(gf):
    """Return the site-wise plaquette RealD field of gf."""
    _require_color_matrix_field(gf)
    return _wrap_core(gf._plaq_field_core(), Field)

def gf_avg_wilson_loop_normalized_tr(gf, l, t):
    """Return the normalized trace of the average l-by-t Wilson loop."""
    _require_color_matrix_field(gf)
    return float(gf._avg_wilson_loop_normalized_tr_core(int(l), int(t)))

def gf_reduce_half(gf):
    """Return a half-size GaugeField constructed from gf."""
    _require_color_matrix_field(gf)
    return _wrap_core(gf._gf_reduce_half_core(), GaugeField)

def set_tr_less_anti_herm_matrix(fc):
    """In-place make fc trace-less anti-Hermitian."""
    _require_color_matrix_field(fc)
    fc._make_tr_less_anti_herm_matrix_core()

def gf_wilson_line_no_comm(wlf, m, gf_ext, path, path_n=None):
    """Set component m of wlf to the Wilson line along path in gf_ext."""
    _require_color_matrix_field(wlf, "gf_wilson_line_no_comm")
    _require_color_matrix_field(gf_ext, "gf_wilson_line_no_comm")
    wlf._gf_wilson_line_no_comm_core(int(m), gf_ext, path, path_n)

def gf_wilson_lines_no_comm(gf_ext, path_list):
    """Return a ColorMatrix field with one Wilson line per path spec."""
    _require_color_matrix_field(gf_ext, "gf_wilson_lines_no_comm")
    multiplicity = len(path_list)
    wlf = Field(DataType.ColorMatrix, geo_resize(gf_ext.geo), multiplicity)
    for m, spec in enumerate(path_list):
        if isinstance(spec, tuple) and len(spec) == 2:
            path, path_n = spec
            gf_wilson_line_no_comm(wlf, m, gf_ext, path, path_n)
        else:
            gf_wilson_line_no_comm(wlf, m, gf_ext, spec)
    return wlf

def set_g_rand_color_matrix_field(fc, rng, sigma, n_steps=1):
    """Fill fc with random color matrices."""
    _require_color_matrix_field(fc)
    fc._set_g_rand_core(rng, sigma, n_steps)

def gf_twist_boundary_at_boundary(gf, lmom=-0.5, mu=3):
    """Modify gf in place at the twisted boundary."""
    _require_color_matrix_field(gf)
    gf.twist_boundary_at_boundary(lmom, mu)

def gf_show_info(gf):
    """Display plaquette and link trace info for gf."""
    _require_color_matrix_field(gf)
    displayln_info(
        f"gf_show_info: plaq = {gf_avg_plaq(gf):.16F} ; "
        f"link_trace = {gf_avg_link_trace(gf):.16F}."
    )

def mk_left_expanded_field(gf):
    """Return a left-expanded copy of gf with its halo refreshed."""
    _require_color_matrix_field(gf)
    gf1 = gf.expanded(1, 0)
    gf1.refresh_expanded_1()
    return gf1

def invert_dwf_qed(
    f_in4d,
    gf1,
    mass,
    m5,
    ls,
    *,
    t_wick_phase_factor_arr=None,
    is_dagger=False,
    stop_rsd=1e-8,
    max_num_iter=50000,
):
    """Solve the 4D domain-wall QED system (M out = in or M^dag out = in)."""
    if not isinstance(f_in4d, FieldCore):
        raise TypeError(f"invert_dwf_qed: expected Field, got {type(f_in4d).__name__}")
    if not isinstance(gf1, FieldCore):
        raise TypeError(f"invert_dwf_qed: expected Field gf1, got {type(gf1).__name__}")
    core = f_in4d._invert_dwf_qed_core(
        gf1,
        float(mass),
        float(m5),
        int(ls),
        t_wick_phase_factor_arr,
        bool(is_dagger),
        float(stop_rsd),
        int(max_num_iter),
    )
    return _wrap_core(core, Field)

def cg_with_m_dwf_qed(
    f_in5d,
    gf1,
    mass,
    m5,
    ls,
    *,
    t_wick_phase_factor_arr=None,
    is_dagger=False,
    stop_rsd=1e-8,
    max_num_iter=50000,
):
    """Solve M^dag M out = in (or M M^dag out = in)."""
    if not isinstance(f_in5d, FieldCore):
        raise TypeError(
            f"cg_with_m_dwf_qed: expected Field, got {type(f_in5d).__name__}"
        )
    if not isinstance(gf1, FieldCore):
        raise TypeError(
            f"cg_with_m_dwf_qed: expected Field gf1, got {type(gf1).__name__}"
        )
    core = f_in5d._cg_with_m_dwf_qed_core(
        gf1,
        float(mass),
        float(m5),
        int(ls),
        t_wick_phase_factor_arr,
        bool(is_dagger),
        float(stop_rsd),
        int(max_num_iter),
    )
    return _wrap_core(core, Field)

def multiply_m_dwf_qed(
    f_in5d, gf1, mass, m5, ls, *, t_wick_phase_factor_arr=None, is_dagger=False
):
    """Apply the 5D domain-wall QED operator."""
    if not isinstance(f_in5d, FieldCore):
        raise TypeError(
            f"multiply_m_dwf_qed: expected Field, got {type(f_in5d).__name__}"
        )
    if not isinstance(gf1, FieldCore):
        raise TypeError(
            f"multiply_m_dwf_qed: expected Field gf1, got {type(gf1).__name__}"
        )
    core = f_in5d._multiply_m_dwf_qed_core(
        gf1,
        float(mass),
        float(m5),
        int(ls),
        t_wick_phase_factor_arr,
        bool(is_dagger),
    )
    return _wrap_core(core, Field)
