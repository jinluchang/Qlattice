# cython: binding=True, embedsignature=True

"""
Private Cython core for leaf-level gauge, topology, flow, contraction and
vector-utility operations. All public wrappers live in pure Python modules;
this leaf only bridges erased C++ field/LatData handles.
"""

from libc.stddef cimport size_t
from libcpp cimport bool
from libcpp.string cimport string as std_string
from libcpp.vector cimport vector as std_vector

from qlat_utils.everything cimport (
        Bool,
        Int,
        Long,
        RealD,
        Coordinate,
        CoordinateD,
        LatData as CppLatData,
        RngState,
        qlat_latdata_handler,
        )
from qlat_utils.coordinate cimport (
        Coordinate as CoordinatePy,
        CoordinateD as CoordinateDPy,
        )
from qlat_utils.lat_data cimport LatData as LatDataPy
from qlat_utils.rng_state cimport RngState as RngStatePy
from qlat_utils.types cimport DataType

from .field_core cimport (
        Field,
        FieldCore,
        SelectedField,
        SelectedFieldCore,
        share_selected_field_selection,
        )
from .field_selection_core cimport FieldSelection, FieldSelectionCore
from .geometry cimport CppGeometry, Geometry as GeometryPy

cdef extern from "qlat/gauge-fixing.h" namespace "qlat":
    cdef cppclass GaugeFixingInfo:
        Bool converged
        Int n_iter
        Int max_iter
        RealD eps
        RealD alpha
        RealD functional
        RealD divergence
        std_vector[RealD] functional_list
        std_vector[RealD] divergence_list

cdef extern from "qlat/field-ops.h" namespace "qlat":
    void gf_ape_smear(
            Field& gf, const Field& gf0, const RealD alpha,
            const Long num_step) except +qlat_latdata_handler
    void gf_ape_smear_no_proj_rescaling(
            Field& gf, const Field& gf0, const RealD alpha,
            const Long num_step) except +qlat_latdata_handler
    void gf_ape_smear_no_proj(
            Field& gf, const Field& gf0, const RealD alpha,
            const Long num_step,
            const RealD& accumulated_alpha) except +qlat_latdata_handler
    void gf_ape_smear_spatial(
            Field& gf, const Field& gf0, const RealD alpha,
            const Long num_step) except +qlat_latdata_handler
    void gf_hyp_smear(
            Field& gf, const Field& gf0, const RealD alpha1,
            const RealD alpha2, const RealD alpha3,
            const Long num_step) except +qlat_latdata_handler
    void prop_smear(
            Field& prop, const Field& gf, const RealD coef,
            const Int num_step, const CoordinateD& mom,
            const bool smear_in_time_dir) except +qlat_latdata_handler
    void prop_smear_qlat_convention(
            Field& prop, const Field& gf, const RealD coef,
            const Int num_step, const CoordinateD& mom,
            const bool smear_in_time_dir,
            const Int mode) except +qlat_latdata_handler
    void prop_spatial_smear_no_comm_vec(
            std_vector[Field]& ff_vec, const Field& gf,
            const RealD coef, const Long step,
            const CoordinateD& mom) except +qlat_latdata_handler
    RealD gf_gauge_functional(
            const Field& gf,
            const std_vector[Int]& dirs) except +qlat_latdata_handler
    RealD gf_gauge_divergence(
            const Field& gf,
            const std_vector[Int]& dirs) except +qlat_latdata_handler
    RealD gf_gauge_unitarity_error(
            const Field& f) except +qlat_latdata_handler
    GaugeFixingInfo gf_fix_gauge(
            Field& gt, const Field& gf,
            const std_vector[Int]& dirs, const Int max_iter,
            const RealD eps, const RealD alpha,
            const Bool verbose,
            const Int check_every) except +qlat_latdata_handler
    GaugeFixingInfo gf_fix_landau_gauge(
            Field& gt, const Field& gf, const Int max_iter,
            const RealD eps, const RealD alpha,
            const Bool verbose,
            const Int check_every) except +qlat_latdata_handler
    GaugeFixingInfo gf_fix_coulomb_gauge(
            Field& gt, const Field& gf, const Int max_iter,
            const RealD eps, const RealD alpha,
            const Bool verbose,
            const Int check_every) except +qlat_latdata_handler
    RealD gf_local_avg_plaq(
            const Field& gf,
            const Coordinate& block_site) except +qlat_latdata_handler
    RealD gf_energy_density(
            const Field& gf) except +qlat_latdata_handler
    void gf_energy_density_field(
            Field& fd, const Field& gf) except +qlat_latdata_handler
    void gf_energy_density_dir_field(
            Field& fd, const Field& gf) except +qlat_latdata_handler
    void set_plaq_flow_z(
            Field& z, const Field& gf,
            const Field& plaq_factor) except +qlat_latdata_handler
    void set_wilson_flow_z(
            Field& z, const Field& gf,
            const RealD c1) except +qlat_latdata_handler
    void gf_wilson_flow_step(
            Field& gf, const Field& gf0,
            const RealD epsilon,
            const RealD c1) except +qlat_latdata_handler
    void gf_wilson_flow_step_euler(
            Field& gf, const Field& gf0,
            const RealD epsilon,
            const RealD c1) except +qlat_latdata_handler
    void gf_stout_smear(
            Field& gf, const Field& gf0,
            const RealD step_size,
            const Long num_step) except +qlat_latdata_handler
    void gf_stout_smear_block(
            Field& gf, const Field& gf0,
            const Coordinate& block_site,
            const RealD step_size,
            const Long num_step) except +qlat_latdata_handler
    void gf_stout_smear_local(
            Field& gf, const Field& gf0,
            const Coordinate& block_site,
            const RealD step_size,
            const Long num_step) except +qlat_latdata_handler
    void set_local_tree_gauge_f_dir(
            Field& f_dir, const CppGeometry& geo,
            const Coordinate& block_site,
            const bool is_uniform,
            const RngState& rs) except +qlat_latdata_handler
    void gt_local_tree_gauge(
            Field& gt_inv, const Field& gf,
            const Field& f_dir,
            const Int num_step) except +qlat_latdata_handler
    void clf_plaq_action_density_field(
            Field& topf,
            const Field& gf) except +qlat_latdata_handler
    void clf_spatial_plaq_action_density_field(
            Field& topf,
            const Field& gf) except +qlat_latdata_handler
    void clf_topology_field(
            Field& topf,
            const Field& gf) except +qlat_latdata_handler
    void clf_topology_field_5(
            Field& topf,
            const Field& gf) except +qlat_latdata_handler
    void clf_topology_field_5_terms(
            Field& topf,
            const Field& gf) except +qlat_latdata_handler
    RealD topology_charge_5(
            const Field& gf) except +qlat_latdata_handler
    void contract_pion(
            CppLatData& ld, const Field& prop,
            const Int tslice_src) except +qlat_latdata_handler
    void contract_pion(
            CppLatData& ld, const SelectedField& prop,
            const Int tslice_src,
            const FieldSelection& fsel) except +qlat_latdata_handler
    void contract_chvp3(
            CppLatData& ld, const SelectedField& prop1,
            const SelectedField& prop2, const Int tslice_src,
            const FieldSelection& fsel) except +qlat_latdata_handler
    void py_contract_chvp_16(
            Field& chvp, const Field& prop1,
            const Field& prop2) except +qlat_latdata_handler
    RealD py_diff_gauge(
            Field& g0, Field& g1) except +qlat_latdata_handler
    void py_diff_prop(
            Field& p0, Field& p1) except +qlat_latdata_handler
    void py_load_gwu_link(
            const char* filename, Field& gf,
            const bool read) except +qlat_latdata_handler
    void py_save_gwu_prop(
            const char* filename,
            Field& prop) except +qlat_latdata_handler
    void py_load_gwu_prop(
            const char* filename,
            Field& prop) except +qlat_latdata_handler
    void py_save_gwu_noiP(
            const char* filename,
            Field& prop) except +qlat_latdata_handler
    void py_load_gwu_noiP(
            const char* filename,
            Field& prop) except +qlat_latdata_handler
    void py_load_qlat_link(
            const std_string& filename,
            Field& gf) except +qlat_latdata_handler
    void py_save_qlat_link(
            const std_string& filename,
            Field& gf) except +qlat_latdata_handler
    void py_random_point_src(
            Field& prop,
            const Int seed) except +qlat_latdata_handler
    void py_make_point_prop(
            Field& prop,
            const Coordinate& sp) except +qlat_latdata_handler
    void py_make_volume_src(
            Field& src, const Int seed, const Int mix_color,
            const Int mix_spin,
            const Int tini) except +qlat_latdata_handler
    void py_local_sequential_source(
            Field& res, Field& src,
            const std_vector[Int]& tseq,
            const Int gammai) except +qlat_latdata_handler
    void py_meson_corrE(
            Field& p1, Field& p2, const Int ga, const Int gb,
            const std_string& filename, const Coordinate& mom,
            const Int invmode, const Int tini,
            const std_string& info,
            const Int shift_end) except +qlat_latdata_handler
    void py_prop4d_conj(
            Field& prop,
            const Int rotate) except +qlat_latdata_handler
    void py_prop4d_src_gamma(
            Field& src, const Int g0,
            const Int Conj) except +qlat_latdata_handler
    void py_prop4d_sink_gamma(
            Field& src, const Int g0,
            const Int Conj) except +qlat_latdata_handler
    void split_fields_vec(
            std_vector[Field]& vec,
            const Field& f) except +qlat_latdata_handler
    void merge_fields_vec(
            Field& f,
            const std_vector[Field]& vec) except +qlat_latdata_handler
    void merge_fields_ms_vec(
            Field& f, const std_vector[Field]& vec,
            const std_vector[Int]& m_vec) except +qlat_latdata_handler

cdef extern from "qlat/vector_utils/utils_read_txt.h" namespace "qlat":
    void corr_dat_create(
            const std_string& filename,
            const std_string& key_T, const std_string& dimN,
            const std_string& info) except +qlat_latdata_handler
    void corr_dat_info(
            const std_string& filename,
            const std_string& info) except +qlat_latdata_handler

cdef FieldCore _as_field(obj, str name):
    if not isinstance(obj, FieldCore):
        raise TypeError(f"{name}: expected a Field, got {type(obj).__name__}")
    return <FieldCore>obj

cdef SelectedFieldCore _as_sfield(obj, str name):
    if not isinstance(obj, SelectedFieldCore):
        raise TypeError(
            f"{name}: expected a SelectedField, got {type(obj).__name__}"
        )
    return <SelectedFieldCore>obj

cdef FieldCore _out_like(FieldCore src, object dtype=None,
                         int multiplicity=-1):
    cdef FieldCore out = FieldCore()
    if dtype is None:
        dtype = src._get_dtype()
    if multiplicity < 0:
        multiplicity = src._get_multiplicity()
    out._init_from_geo(dtype, src._get_geo(), multiplicity)
    return out

cdef std_vector[Int] _int_vec(object values):
    cdef std_vector[Int] out
    cdef Py_ssize_t i
    out.resize(len(values))
    for i in range(len(values)):
        out[i] = <Int>int(values[i])
    return out

cdef CoordinatePy _as_coordinate(object value, str name):
    if value is None:
        return CoordinatePy()
    if not isinstance(value, CoordinatePy):
        raise TypeError(
            f"{name}: expected a Coordinate or None, got "
            f"{type(value).__name__}"
        )
    return <CoordinatePy>value

cdef CoordinateDPy _as_coordinate_d(object value, str name):
    if value is None:
        return CoordinateDPy()
    if isinstance(value, CoordinateDPy):
        return <CoordinateDPy>value
    if isinstance(value, CoordinatePy):
        return CoordinateDPy(value)
    raise TypeError(
        f"{name}: expected a CoordinateD or None, got "
        f"{type(value).__name__}"
    )

cdef bytes _as_bytes(object value):
    return str(value).encode()

### -------------------------------------------------------------------
### Smear and propagator smearing

def gf_ape_smear_core(object gf, double alpha, long num_step, int kind,
                      double alpha1=0.0, double alpha2=0.0,
                      double alpha3=0.0, double accumulated_alpha=0.5):
    cdef FieldCore gf_c = _as_field(gf, "gf_ape_smear")
    cdef FieldCore out = _out_like(gf_c)
    if kind == 0:
        gf_ape_smear(out.xx, gf_c.xx, alpha, num_step)
    elif kind == 2:
        gf_ape_smear_no_proj_rescaling(
            out.xx, gf_c.xx, alpha, num_step
        )
    elif kind == 3:
        gf_ape_smear_no_proj(
            out.xx, gf_c.xx, alpha, num_step, accumulated_alpha
        )
    elif kind == 4:
        gf_ape_smear_spatial(out.xx, gf_c.xx, alpha, num_step)
    elif kind == 5:
        gf_hyp_smear(
            out.xx, gf_c.xx, alpha1, alpha2, alpha3, num_step
        )
    else:
        raise ValueError(f"gf_ape_smear_core: unknown kind {kind}")
    return out

def prop_smear_core(object prop, object gf, double coef, int num_step,
                    object mom=None, bint smear_in_time_dir=False,
                    str mode="qlat"):
    cdef FieldCore prop_c = _as_field(prop, "prop_smear")
    cdef FieldCore gf_c = _as_field(gf, "prop_smear")
    cdef CoordinateDPy mom_c = _as_coordinate_d(mom, "prop_smear")
    cdef FieldCore out = prop_c._copy_core()
    if mode == "standard":
        prop_smear(
            out.xx, gf_c.xx, coef, num_step, mom_c.xx,
            <bool>smear_in_time_dir
        )
    elif mode == "qlat":
        prop_smear_qlat_convention(
            out.xx, gf_c.xx, coef, num_step, mom_c.xx,
            <bool>smear_in_time_dir, 1
        )
    else:
        raise ValueError(f"prop_smear_core: unknown mode {mode!r}")
    return out

def prop_spatial_smear_no_comm_core(object ff_list, object gf,
                                    double coef, long step,
                                    object mom=None):
    cdef FieldCore gf_c = _as_field(gf, "prop_spatial_smear_no_comm")
    cdef CoordinateDPy mom_c = _as_coordinate_d(
        mom, "prop_spatial_smear_no_comm"
    )
    cdef std_vector[Field] vec
    cdef Py_ssize_t i, n = len(ff_list)
    vec.resize(n)
    for i in range(n):
        vec[i] = _as_field(
            ff_list[i], "prop_spatial_smear_no_comm"
        ).xx
    prop_spatial_smear_no_comm_vec(
        vec, gf_c.xx, coef, step, mom_c.xx
    )
    for i in range(n):
        _as_field(
            ff_list[i], "prop_spatial_smear_no_comm"
        ).xx = vec[i]

### -------------------------------------------------------------------
### Gauge fixing

cdef dict _gauge_fixing_info_dict(GaugeFixingInfo info, str gauge_name):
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

def gf_gauge_functional_core(object gf, object dirs):
    cdef FieldCore gf_c = _as_field(gf, "get_gauge_functional")
    return float(gf_gauge_functional(gf_c.xx, _int_vec(dirs)))

def gf_gauge_divergence_core(object gf, object dirs):
    cdef FieldCore gf_c = _as_field(gf, "get_gauge_divergence")
    return float(gf_gauge_divergence(gf_c.xx, _int_vec(dirs)))

def gf_gauge_unitarity_error_core(object gf):
    cdef FieldCore gf_c = _as_field(gf, "get_unitarity_error")
    return float(gf_gauge_unitarity_error(gf_c.xx))

def gf_fix_gauge_core(object gf, object dirs, str kind, int max_iter,
                      double eps, double alpha, bint verbose,
                      int check_every):
    cdef FieldCore gf_c = _as_field(gf, "fix_gauge")
    cdef FieldCore gt = FieldCore()
    cdef GaugeFixingInfo info
    cdef std_vector[Int] dirs_v = _int_vec(dirs)
    gt._init_from_geo(DataType.ColorMatrix, gf_c._get_geo(), 1)
    if kind == "dirs":
        info = gf_fix_gauge(
            gt.xx, gf_c.xx, dirs_v, max_iter, eps, alpha,
            <Bool>verbose, check_every
        )
    elif kind == "landau":
        info = gf_fix_landau_gauge(
            gt.xx, gf_c.xx, max_iter, eps, alpha,
            <Bool>verbose, check_every
        )
    elif kind == "coulomb":
        info = gf_fix_coulomb_gauge(
            gt.xx, gf_c.xx, max_iter, eps, alpha,
            <Bool>verbose, check_every
        )
    else:
        raise ValueError(f"gf_fix_gauge_core: unknown kind {kind!r}")
    return (gt, _gauge_fixing_info_dict(info, "custom" if kind == "dirs" else kind))

### -------------------------------------------------------------------
### Topology / action density

def gf_topology_core(object gf, int kind):
    cdef FieldCore gf_c = _as_field(gf, "gf_topology")
    cdef FieldCore out
    if kind == 4:
        out = _out_like(gf_c, DataType.RealD, 5)
        clf_topology_field_5_terms(out.xx, gf_c.xx)
    elif kind == 0:
        out = _out_like(gf_c, DataType.RealD, 1)
        clf_plaq_action_density_field(out.xx, gf_c.xx)
    elif kind == 1:
        out = _out_like(gf_c, DataType.RealD, 1)
        clf_spatial_plaq_action_density_field(out.xx, gf_c.xx)
    elif kind == 2:
        out = _out_like(gf_c, DataType.RealD, 1)
        clf_topology_field(out.xx, gf_c.xx)
    elif kind == 3:
        out = _out_like(gf_c, DataType.RealD, 1)
        clf_topology_field_5(out.xx, gf_c.xx)
    else:
        raise ValueError(f"gf_topology_core: unknown kind {kind}")
    return out

def gf_topology_charge_5_core(object gf):
    cdef FieldCore gf_c = _as_field(gf, "gf_topology_charge_5")
    return float(topology_charge_5(gf_c.xx))

### -------------------------------------------------------------------
### Wilson flow and stout smearing

def gf_energy_density_core(object gf):
    cdef FieldCore gf_c = _as_field(gf, "gf_energy_density")
    return float(gf_energy_density(gf_c.xx))

def gf_energy_density_field_core(object gf):
    cdef FieldCore gf_c = _as_field(gf, "gf_energy_density_field")
    cdef FieldCore out = _out_like(gf_c, DataType.RealD, 1)
    gf_energy_density_field(out.xx, gf_c.xx)
    return out

def gf_energy_density_dir_field_core(object gf):
    cdef FieldCore gf_c = _as_field(
        gf, "gf_energy_density_dir_field"
    )
    cdef FieldCore out = _out_like(gf_c, DataType.RealD, 6)
    gf_energy_density_dir_field(out.xx, gf_c.xx)
    return out

def gf_plaq_flow_force_core(object gf, object plaq_factor):
    cdef FieldCore gf_c = _as_field(gf, "gf_plaq_flow_force")
    cdef FieldCore pf_c = _as_field(
        plaq_factor, "gf_plaq_flow_force"
    )
    cdef FieldCore out = _out_like(gf_c, DataType.ColorMatrix, 4)
    set_plaq_flow_z(out.xx, gf_c.xx, pf_c.xx)
    return out

def gf_wilson_flow_force_core(object gf, double c1=0.0):
    cdef FieldCore gf_c = _as_field(gf, "gf_wilson_flow_force")
    cdef FieldCore out = _out_like(gf_c, DataType.ColorMatrix, 4)
    set_wilson_flow_z(out.xx, gf_c.xx, c1)
    return out

def gf_wilson_flow_step_core(object gf, double epsilon, double c1=0.0,
                             bint euler=False):
    cdef FieldCore gf_c = _as_field(gf, "gf_wilson_flow_step")
    cdef FieldCore out = _out_like(gf_c)
    if euler:
        gf_wilson_flow_step_euler(out.xx, gf_c.xx, epsilon, c1)
    else:
        gf_wilson_flow_step(out.xx, gf_c.xx, epsilon, c1)
    return out

def gf_stout_smear_core(object gf, double step_size, long num_step):
    cdef FieldCore gf_c = _as_field(gf, "gf_stout_smear")
    cdef FieldCore out = _out_like(gf_c)
    gf_stout_smear(out.xx, gf_c.xx, step_size, num_step)
    return out

def gf_stout_smear_block_core(object gf, object block_site,
                              double step_size, long num_step):
    cdef FieldCore gf_c = _as_field(gf, "gf_stout_smear_block")
    cdef CoordinatePy block_c = _as_coordinate(
        block_site, "gf_stout_smear_block"
    )
    cdef FieldCore out = _out_like(gf_c)
    gf_stout_smear_block(
        out.xx, gf_c.xx, block_c.xx, step_size, num_step
    )
    return out

def gf_stout_smear_local_core(object gf, object block_site,
                              double step_size, long num_step):
    cdef FieldCore gf_c = _as_field(gf, "gf_stout_smear_local")
    cdef CoordinatePy block_c = _as_coordinate(
        block_site, "gf_stout_smear_local"
    )
    cdef FieldCore out = _out_like(gf_c)
    gf_stout_smear_local(
        out.xx, gf_c.xx, block_c.xx, step_size, num_step
    )
    return out

def gf_local_avg_plaq_core(object gf, object block_site):
    cdef FieldCore gf_c = _as_field(gf, "gf_local_avg_plaq")
    cdef CoordinatePy block_c = _as_coordinate(
        block_site, "gf_local_avg_plaq"
    )
    return float(gf_local_avg_plaq(gf_c.xx, block_c.xx))

def mk_local_tree_gauge_f_dir_core(object geo, object block_site,
                                   bint is_uniform, object rng):
    cdef GeometryPy geo_c
    cdef CoordinatePy block_c = _as_coordinate(
        block_site, "mk_local_tree_gauge_f_dir"
    )
    cdef RngStatePy rng_c
    cdef FieldCore out
    if not isinstance(geo, GeometryPy):
        raise TypeError(
            "mk_local_tree_gauge_f_dir: geo must be a Geometry, got "
            f"{type(geo).__name__}"
        )
    if not isinstance(rng, RngStatePy):
        raise TypeError(
            "mk_local_tree_gauge_f_dir: rng must be an RngState, got "
            f"{type(rng).__name__}"
        )
    geo_c = <GeometryPy>geo
    rng_c = <RngStatePy>rng
    out = FieldCore()
    out._init_from_geo(DataType.Int, geo_c, 1)
    set_local_tree_gauge_f_dir(
        out.xx, geo_c.xx, block_c.xx, <bool>is_uniform, rng_c.xx
    )
    return out

def gt_local_tree_gauge_core(object gf, object f_dir, int num_step):
    cdef FieldCore gf_c = _as_field(gf, "gt_local_tree_gauge")
    cdef FieldCore fd_c = _as_field(f_dir, "gt_local_tree_gauge")
    cdef FieldCore out = _out_like(gf_c, DataType.ColorMatrix, 1)
    gt_local_tree_gauge(out.xx, gf_c.xx, fd_c.xx, num_step)
    return out

### -------------------------------------------------------------------
### Contractions

cdef object _contract_pion(object prop, int tslice):
    cdef FieldCore prop_c
    cdef SelectedFieldCore s_prop_c
    cdef LatDataPy ld = LatDataPy()
    if isinstance(prop, SelectedFieldCore):
        s_prop_c = <SelectedFieldCore>prop
        if not s_prop_c.xx.get_fsel().f_rank.initialized:
            raise ValueError("contract_pion_field: field selection not initialized")
        contract_pion(ld.xx, s_prop_c.xx, tslice, s_prop_c.xx.get_fsel())
        return ld
    prop_c = _as_field(prop, "contract_pion_field")
    contract_pion(ld.xx, prop_c.xx, tslice)
    return ld

def contract_pion_field_core(object prop, int tslice):
    return _contract_pion(prop, tslice)

def contract_chvp3_field_core(object prop1, object prop2, int tslice):
    cdef SelectedFieldCore p1 = _as_sfield(prop1, "contract_chvp3_field")
    cdef SelectedFieldCore p2 = _as_sfield(prop2, "contract_chvp3_field")
    cdef LatDataPy ld = LatDataPy()
    if not p1.xx.get_fsel().f_rank.initialized:
        raise ValueError("contract_chvp3_field: field selection not initialized")
    contract_chvp3(
        ld.xx, p1.xx, p2.xx, tslice, p1.xx.get_fsel()
    )
    return ld

def contract_chvp_16_core(object prop1, object prop2):
    cdef FieldCore p1 = _as_field(prop1, "contract_chvp_16")
    cdef FieldCore p2 = _as_field(prop2, "contract_chvp_16")
    cdef FieldCore out = _out_like(p1, DataType.ComplexD, 1)
    py_contract_chvp_16(out.xx, p1.xx, p2.xx)
    return out

### -------------------------------------------------------------------
### Vector utilities

def diff_gauge_core(object g0, object g1):
    cdef FieldCore g0_c = _as_field(g0, "diff_gauge")
    cdef FieldCore g1_c = _as_field(g1, "diff_gauge")
    return float(py_diff_gauge(g0_c.xx, g1_c.xx))

def diff_prop_core(object p0, object p1):
    cdef FieldCore p0_c = _as_field(p0, "diff_prop")
    cdef FieldCore p1_c = _as_field(p1, "diff_prop")
    py_diff_prop(p0_c.xx, p1_c.xx)

def load_gwu_link_core(object gf, object path):
    cdef FieldCore gf_c = _as_field(gf, "load_gwu_link")
    cdef bytes path_b = _as_bytes(path)
    py_load_gwu_link(<const char*>path_b, gf_c.xx, True)

def save_gwu_prop_core(object prop, object path):
    cdef FieldCore prop_c = _as_field(prop, "save_gwu_prop")
    cdef bytes path_b = _as_bytes(path)
    py_save_gwu_prop(<const char*>path_b, prop_c.xx)

def load_gwu_prop_core(object prop, object path):
    cdef FieldCore prop_c = _as_field(prop, "load_gwu_prop")
    cdef bytes path_b = _as_bytes(path)
    py_load_gwu_prop(<const char*>path_b, prop_c.xx)

def save_gwu_noiP_core(object prop, object path):
    cdef FieldCore prop_c = _as_field(prop, "save_gwu_noiP")
    cdef bytes path_b = _as_bytes(path)
    py_save_gwu_noiP(<const char*>path_b, prop_c.xx)

def load_gwu_noiP_core(object prop, object path):
    cdef FieldCore prop_c = _as_field(prop, "load_gwu_noiP")
    cdef bytes path_b = _as_bytes(path)
    py_load_gwu_noiP(<const char*>path_b, prop_c.xx)

def load_qlat_link_core(object gf, object path):
    cdef FieldCore gf_c = _as_field(gf, "load_qlat_link")
    py_load_qlat_link(str(path).encode(), gf_c.xx)

def save_qlat_link_core(object gf, object path):
    cdef FieldCore gf_c = _as_field(gf, "save_qlat_link")
    py_save_qlat_link(str(path).encode(), gf_c.xx)

def random_point_src_core(object prop, int seed=0):
    cdef FieldCore prop_c = _as_field(prop, "random_point_src")
    py_random_point_src(prop_c.xx, seed)

def make_point_prop_core(object prop, object sp=None):
    cdef FieldCore prop_c = _as_field(prop, "make_point_prop")
    cdef CoordinatePy sp_c = _as_coordinate(sp, "make_point_prop")
    py_make_point_prop(prop_c.xx, sp_c.xx)

def make_volume_src_core(object prop, int seed=0, int mix_color=0,
                         int mix_spin=0, int tini=-1):
    cdef FieldCore prop_c = _as_field(prop, "make_volume_src")
    py_make_volume_src(
        prop_c.xx, seed, mix_color, mix_spin, tini
    )

def local_sequential_source_core(object res, object src, object tseq,
                                 int gammai=-1):
    cdef FieldCore res_c = _as_field(res, "local_sequential_source")
    cdef FieldCore src_c = _as_field(src, "local_sequential_source")
    py_local_sequential_source(
        res_c.xx, src_c.xx, _int_vec(tseq), gammai
    )

def meson_corr_core(object p0, object p1, object filename, int g0,
                    int g1, int tini=0, int invmode=1, object info="NONE",
                    int shift_end=1, object mom=None):
    cdef FieldCore p0_c = _as_field(p0, "meson_corr")
    cdef FieldCore p1_c = _as_field(p1, "meson_corr")
    cdef CoordinatePy mom_c = _as_coordinate(mom, "meson_corr")
    py_meson_corrE(
        p0_c.xx, p1_c.xx, g0, g1, _as_bytes(filename),
        mom_c.xx, invmode, tini, _as_bytes(info), shift_end
    )

def corr_dat_create_core(object filename, object key_T, object dimN,
                         object info="NONE"):
    corr_dat_create(
        _as_bytes(filename), _as_bytes(key_T), _as_bytes(dimN),
        _as_bytes(info)
    )

def corr_dat_info_core(object filename, object info="NONE"):
    corr_dat_info(_as_bytes(filename), _as_bytes(info))

def prop4d_conj_core(object prop, int rotate=1):
    cdef FieldCore prop_c = _as_field(prop, "prop4d_conj")
    py_prop4d_conj(prop_c.xx, rotate)

def prop4d_src_gamma_core(object prop, int g0=0, int conj=0):
    cdef FieldCore prop_c = _as_field(prop, "prop4d_src_gamma")
    py_prop4d_src_gamma(prop_c.xx, g0, conj)

def prop4d_sink_gamma_core(object prop, int g0=0, int conj=0):
    cdef FieldCore prop_c = _as_field(prop, "prop4d_sink_gamma")
    py_prop4d_sink_gamma(prop_c.xx, g0, conj)

### -------------------------------------------------------------------
### Split and merge fields

def split_fields_core(object fs, object f):
    cdef FieldCore f_c = _as_field(f, "split_fields")
    cdef std_vector[Field] vec
    cdef Py_ssize_t i, n = len(fs)
    if n < 1:
        raise ValueError("split_fields: fs must be non-empty")
    vec.resize(n)
    for i in range(n):
        if not isinstance(fs[i], FieldCore):
            raise TypeError(
                f"split_fields: fs[{i}] must be a Field, got "
                f"{type(fs[i]).__name__}"
            )
        vec[i] = (<FieldCore>fs[i]).xx
    split_fields_vec(vec, f_c.xx)
    for i in range(n):
        (<FieldCore>fs[i]).xx = vec[i]

def merge_fields_core(object f, object fs):
    cdef FieldCore f_c = _as_field(f, "merge_fields")
    cdef std_vector[Field] vec
    cdef Py_ssize_t i, n = len(fs)
    vec.resize(n)
    for i in range(n):
        vec[i] = _as_field(fs[i], "merge_fields").xx
    merge_fields_vec(f_c.xx, vec)

def merge_fields_ms_core(object f, object fms):
    cdef FieldCore f_c = _as_field(f, "merge_fields_ms")
    cdef std_vector[Field] vec
    cdef std_vector[Int] m_vec
    cdef Py_ssize_t i, n = len(fms)
    vec.resize(n)
    m_vec.resize(n)
    for i in range(n):
        vec[i] = _as_field(fms[i][0], "merge_fields_ms").xx
        m_vec[i] = <Int>int(fms[i][1])
    merge_fields_ms_vec(f_c.xx, vec, m_vec)
