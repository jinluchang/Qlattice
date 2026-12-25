#pragma once

#include <qlat-utils/lat-data.h>
#include <qlat/comm-plan.h>
#include <qlat/core.h>
#include <qlat/field-meta.h>
#include <qlat/gauge-fixing.h>
#include <qlat/qm-action.h>
#include <qlat/scalar-action.h>

#include <cstddef>
#include <string>
#include <vector>

namespace qlat
{  //

struct FermionAction;
struct InverterDomainWall;

// Handle-based CommPlan / expanded-field refresh operations.  The marks
// argument of make_comm_plan must be a Char Field.
API CommPlan make_comm_plan(const Field& marks);
API void refresh_expanded(Field& f, const CommPlan& plan);
API void refresh_expanded(Field& f);
API void refresh_expanded_1(Field& f);

// Erased handle operations for gauge smearing/flow/topology/gauge fixing,
// contraction and the vector-utility bridges.  All argument checks and
// element dispatch are shared runtime code in lib/field-ops.cpp.
API void gf_ape_smear(Field& gf, const Field& gf0, RealD alpha, Long num_step);
API void gf_su_projection(Field& gf, RealD tolerance);
API void gf_ape_smear_no_proj_rescaling(Field& gf, const Field& gf0,
                                        RealD alpha, Long num_step);
API void gf_ape_smear_no_proj(Field& gf, const Field& gf0, RealD alpha,
                              Long num_step, const RealD& accumulated_alpha);
API void gf_ape_smear_spatial(Field& gf, const Field& gf0, RealD alpha,
                              Long num_step);
API void gf_hyp_smear(Field& gf, const Field& gf0, RealD alpha1, RealD alpha2,
                      RealD alpha3, Long num_step);
API void prop_smear(Field& prop, const Field& gf, RealD coef, Int num_step,
                    const CoordinateD& mom, bool smear_in_time_dir);
API void prop_smear_qlat_convention(Field& prop, const Field& gf, RealD coef,
                                    Int num_step, const CoordinateD& mom,
                                    bool smear_in_time_dir, Int mode);
API void prop_spatial_smear_no_comm_vec(std::vector<Field>& ff_vec,
                                        const Field& gf, RealD coef, Long step,
                                        const CoordinateD& mom);
API RealD gf_local_avg_plaq(const Field& gf, const Coordinate& block_site);
API void gf_stout_smear(Field& gf, const Field& gf0, RealD step_size,
                        Long num_step);
API void gf_stout_smear_block(Field& gf, const Field& gf0,
                              const Coordinate& block_site, RealD step_size,
                              Long num_step);
API void gf_stout_smear_local(Field& gf, const Field& gf0,
                              const Coordinate& block_site, RealD step_size,
                              Long num_step);
API RealD gf_energy_density(const Field& gf);
API void gf_energy_density_field(Field& fd, const Field& gf);
API void gf_energy_density_dir_field(Field& fd, const Field& gf);
API void set_plaq_flow_z(Field& z, const Field& gf, const Field& plaq_factor);
API void set_wilson_flow_z(Field& z, const Field& gf, RealD c1);
API void gf_wilson_flow_step(Field& gf, const Field& gf0, RealD epsilon,
                             RealD c1);
API void gf_wilson_flow_step_euler(Field& gf, const Field& gf0, RealD epsilon,
                                   RealD c1);
API void set_local_tree_gauge_f_dir(Field& f_dir, const Geometry& geo,
                                    const Coordinate& block_site,
                                    bool is_uniform, const RngState& rs);
API void gt_local_tree_gauge(Field& gt_inv, const Field& gf, const Field& f_dir,
                             Int num_step);
API void clf_plaq_action_density_field(Field& topf, const Field& gf);
API void clf_spatial_plaq_action_density_field(Field& topf, const Field& gf);
API void clf_topology_field(Field& topf, const Field& gf);
API void clf_topology_field_5(Field& topf, const Field& gf);
API void clf_topology_field_5_terms(Field& topf, const Field& gf);
API RealD topology_charge_5(const Field& gf);
API RealD gf_gauge_functional(const Field& gf, const std::vector<Int>& dirs);
API RealD gf_gauge_divergence(const Field& gf, const std::vector<Int>& dirs);
API RealD gf_gauge_unitarity_error(const Field& f);
API GaugeFixingInfo gf_fix_gauge(Field& gt, const Field& gf,
                                 const std::vector<Int>& dirs, Int max_iter,
                                 RealD eps, RealD alpha, bool verbose,
                                 Int check_every);
API GaugeFixingInfo gf_fix_landau_gauge(Field& gt, const Field& gf,
                                        Int max_iter, RealD eps, RealD alpha,
                                        bool verbose, Int check_every);
API GaugeFixingInfo gf_fix_coulomb_gauge(Field& gt, const Field& gf,
                                         Int max_iter, RealD eps, RealD alpha,
                                         bool verbose, Int check_every);

API void contract_pion(LatData& ld, const Field& prop, Int tslice_src);
API void contract_pion(LatData& ld, const SelectedField& prop, Int tslice_src,
                       const FieldSelection& fsel);
API void contract_chvp3(LatData& ld, const SelectedField& prop1,
                        const SelectedField& prop2, Int tslice_src,
                        const FieldSelection& fsel);
API void py_contract_chvp_16(Field& chvp, const Field& prop1,
                             const Field& prop2);
API RealD py_diff_gauge(Field& g0, Field& g1);
API void py_diff_prop(Field& p0, Field& p1);
API void ff_apply_gauge_transformation(Field& ff, const Field& ff0,
                                       const Field& gt);
API void prop_apply_gauge_transformation(Field& prop, const Field& prop0,
                                         const Field& gt);
API void prop_apply_gauge_transformation(SelectedField& prop,
                                         const SelectedField& prop0,
                                         const Field& gt,
                                         const FieldSelection& fsel);
API void prop_apply_gauge_transformation(SelectedPoints& prop,
                                         const SelectedPoints& prop0,
                                         const Field& gt,
                                         const PointsSelection& psel);
API void py_load_gwu_link(const char* filename, Field& gf, bool read);
API void py_save_gwu_prop(const char* filename, Field& prop);
API void py_load_gwu_prop(const char* filename, Field& prop);
API void py_save_gwu_noiP(const char* filename, Field& prop);
API void py_load_gwu_noiP(const char* filename, Field& prop);
API void py_load_qlat_link(const std::string& filename, Field& gf);
API void py_save_qlat_link(const std::string& filename, Field& gf);
API void py_random_point_src(Field& prop, Int seed);
API void py_make_point_prop(Field& prop, const Coordinate& sp);
API void py_make_volume_src(Field& src, Int seed, Int mix_color, Int mix_spin,
                            Int tini);
API void py_local_sequential_source(Field& res, Field& src,
                                    const std::vector<Int>& tseq, Int gammai);
API void py_meson_corrE(Field& p1, Field& p2, Int ga, Int gb,
                        const std::string& filename, const Coordinate& mom,
                        Int invmode, Int tini, const std::string& info,
                        Int shift_end);
API void py_prop4d_conj(Field& prop, Int rotate);
API void py_prop4d_src_gamma(Field& src, Int g0, Int Conj);
API void py_prop4d_sink_gamma(Field& src, Int g0, Int Conj);

// Erased wrappers retained for the Cython core modules.
API std::vector<double> py_get_omega_fermion_action_re(const FermionAction& fa);
API std::vector<double> py_get_omega_fermion_action_im(const FermionAction& fa);
API void py_set_stop_rsd_inverter_domain_wall(InverterDomainWall& inv,
                                              RealD stop_rsd);
API void py_set_max_num_iter_inverter_domain_wall(InverterDomainWall& inv,
                                                  Long max_num_iter);
API void py_set_max_mixed_precision_cycle_inverter_domain_wall(
    InverterDomainWall& inv, Long max_mixed_precision_cycle);
API void invert_prop_dw(Field& sol, const Field& src,
                        const InverterDomainWall& inv);
API void py_set_rand_u1_src_psel(Field& prop, Field& fu1,
                                 const PointsSelection& psel,
                                 const Geometry& geo, const RngState& rs);
API void py_set_rand_u1_sol_psel(SelectedPoints& sp_prop, const Field& prop,
                                 const Field& fu1, const PointsSelection& psel);
API void py_set_rand_u1_src_fsel(Field& prop, Field& fu1,
                                 const FieldSelection& fsel,
                                 const RngState& rs);
API void py_set_rand_u1_sol_fsel(SelectedField& sf_prop, const Field& prop,
                                 const Field& fu1, const FieldSelection& fsel);
API void set_ff_vec_from_prop_vec(std::vector<Field>& ff_vec,
                                  const Field& prop);
API void set_prop_from_ff_vec_vec(Field& prop,
                                  const std::vector<Field>& ff_vec);

API void qswap_cast(Field& f1, Field& f2);
API void qswap_cast(SelectedField& f1, SelectedField& f2);
API void qswap_cast(SelectedPoints& f1, SelectedPoints& f2);
API Geometry qswap_cast(Field& f1, SelectedPoints& f2);
API Geometry qswap_cast(Field& f1, SelectedPoints& f2, const Geometry& geo2);
API Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2);
API Geometry qswap_cast(SelectedField& f1, SelectedPoints& f2,
                        const Geometry& geo2);
API void qswap_cast(PointsSelection& f1, SelectedPoints& f2,
                    Coordinate& total_site2);
API void field_shift(Field& f, const Field& f1, const Coordinate& shift);
API void field_shift(SelectedField& sf, FieldSelection& fsel,
                     const SelectedField& sf0, const FieldSelection& fsel0,
                     const Coordinate& shift, bool is_reflect);

API RealD scalar_action_action_node(ScalarAction& a, const Field& f);
API RealD scalar_action_hmc_m_hamilton_node(ScalarAction& a,
                                            const Field& sm_complex,
                                            const Field& masses);
API void scalar_action_hmc_set_force(ScalarAction& a, Field& sm_force,
                                     const Field& sf);
API void scalar_action_hmc_field_evolve(ScalarAction& a, Field& sf_complex,
                                        const Field& sm_complex,
                                        const Field& masses, RealD step_size);
API RealD scalar_action_sum_sq(ScalarAction& a, const Field& f);
API void scalar_action_axial_current_node(ScalarAction& a, Field& axial_current,
                                          const Field& sf);
API void scalar_action_hmc_set_rand_momentum(ScalarAction& a, Field& sm_complex,
                                             const Field& masses,
                                             const RngState& rs);
API void scalar_action_hmc_predict_field(ScalarAction& a, Field& field_ft,
                                         const Field& momentum_ft,
                                         const Field& masses, RealD vev_sigma);
API void scalar_action_get_polar_field(ScalarAction& a, Field& polar_fields,
                                       const Field& sf);
API void scalar_action_hmc_estimate_mass(ScalarAction& a, Field& masses,
                                         const Field& field_ft,
                                         const Field& force_ft, RealD phi0);
API void scalar_action_to_mass_factor(ScalarAction& a, Field& sin_domega);
API RealD qm_action_action_node(QMAction& a, Field& f);
API RealD qm_action_hmc_m_hamilton_node(QMAction& a, const Field& mf);
API RealD qm_action_sum_sq(QMAction& a, const Field& f);
API void qm_action_hmc_set_force(QMAction& a, Field& force, Field& f);
API void qm_action_hmc_field_evolve(QMAction& a, Field& f, const Field& mf,
                                    RealD step_size);
API void qm_action_hmc_set_rand_momentum(QMAction& a, Field& mf,
                                         const RngState& rs);

API void py_set_marks_field_all(Field& marks, const Geometry& geo,
                                Int multiplicity, const std::string& tag);
API void py_set_phase_field(Field& f, const CoordinateD& lmom);
API void reflect_field(Field& f);
API void shuffle_field_vec(std::vector<Field>& fs, const Field& f,
                           const Coordinate& new_size_node);
API void shuffle_field_back_vec(Field& f, const std::vector<Field>& fs,
                                const Coordinate& new_size_node);
// Type-erased Field split/merge.  The output vector/field is overwritten;
// split_fields requires a non-empty vec with vec.size() dividing the field
// multiplicity, merge_fields requires uniform dtype/geometry/multiplicity,
// and merge_fields_ms selects one component from each input field.
// Cheap memory-type policy: split/merge outputs adopt Acc only when the
// source(s) are explicitly Acc on a CUDA/HIP build; every other or mixed
// source (Cpu, Both, legacy Uvm/Comm) produces Cpu output (never an implicit
// Both promotion).  Operands keep their own types; mixed operands are staged
// on the execution side.  CPU-only builds always produce Cpu output.
API void split_fields(std::vector<Field>& vec, const Field& f);
API void merge_fields(Field& f, const std::vector<Field>& vec);
// Same as merge_fields, but multiplies every merged component by `scale`.
// This lets the FFT pipeline fuse normalization into the merge pass.
API void merge_fields_scaled(Field& f, const std::vector<Field>& vec,
                             const RealD scale);
API void merge_fields_ms(Field& f, const std::vector<Field>& vec,
                         const std::vector<Int>& m_vec);
// Explicit-memory-type variants used by the FFT internals.  The explicit
// target wins (Acc is normalized to Cpu on CPU-only builds so no Acc label
// leaks into DataView/Python); public split/merge derive an Acc/Cpu target
// from the inputs.
API void split_fields(std::vector<Field>& vec, const Field& f,
                      const MemType mem_type);
API void merge_fields_scaled(Field& f, const std::vector<Field>& vec,
                             const RealD scale, const MemType mem_type);
// Shallow handle helpers for the Python/Cython FFT wrapper.  These do not copy
// field data and do not change memory types.
API Field field_handle_copy(const Field& src);
API void field_handle_take(Field& dst, Field& src);
// If `f` is a dual-buffer Both field, copy its host side to its accelerator
// side.  Other memory types are left unchanged.  This lets Python callers make
// host-side edits visible before a C++ operation consumes the field.
API void field_handle_sync_to_acc(Field& f);
API void py_fft_complex_fields_vec(std::vector<Field>& vec,
                                   const std::vector<int>& fft_dirs,
                                   const std::vector<int>& fft_is_forwards,
                                   bool is_normalizing = false);

// Additional erased field/selected/points arithmetic and query wrappers.
API void gf_reduce_half(Field& hgf, const Field& gf);
API RealD gf_avg_plaq(const Field& gf);
API RealD gf_avg_spatial_plaq(const Field& gf);
API RealD gf_avg_link_trace(const Field& gf);
API void gf_plaq_field(Field& f_plaq, const Field& gf);
API void unitarize(Field& gf);
API void make_tr_less_anti_herm_matrix(Field& fc);
API void twist_boundary_at_boundary(Field& gf, const RealD lmom, const Int mu);
API ColorMatrix gf_avg_wilson_loop(const Field& gf, const Int l, const Int t);
API void set_g_rand_color_matrix_field(Field& fc, const RngState& rs,
                                       const RealD sigma, const Int n_step);
API void gf_wilson_line_no_comm(Field& wilson_line_field,
                                const Int wilson_line_field_m,
                                const Field& gf_ext,
                                const std::vector<Int>& path);
API void gf_wilson_line_no_comm(Field& wilson_line_field,
                                const Int wilson_line_field_m,
                                const Field& gf_ext,
                                const std::vector<Int>& path,
                                const std::vector<Int>& path_n);
API void gt_apply_gauge_transformation(Field& gt0, const Field& gt1);
API void gt_apply_gauge_transformation(Field& gt, const Field& gt0,
                                       const Field& gt1);
API void gf_apply_gauge_transformation(Field& gf, const Field& gf0,
                                       const Field& gt, const bool is_dagger);
API void gt_invert(Field& gt, const Field& gt0);
API Long invert_dwf_qed(Field& f_out4d, const Field& f_in4d, const Field& gf1,
                        const RealD mass, const RealD m5, const Int ls,
                        const vector<ComplexD>& t_wick_phase_factor_vec,
                        const bool is_dagger, const RealD stop_rsd,
                        const Long max_num_iter);
API Long cg_with_m_dwf_qed(Field& f_out5d, const Field& f_in5d,
                           const Field& gf1, const RealD mass, const RealD m5,
                           const Int ls,
                           const vector<ComplexD>& t_wick_phase_factor_vec,
                           const bool is_dagger, const RealD stop_rsd,
                           const Long max_num_iter);
API void multiply_m_dwf_qed(Field& f_out, const Field& f_in, const Field& gf1,
                            const RealD mass, const RealD m5, const Int ls,
                            const vector<ComplexD>& t_wick_phase_factor_vec,
                            const bool is_dagger);
API void set_unit(Field& f, const ComplexD& coef);
API void qnorm_field(Field& f, const Field& f1);
API void set_u_rand(Field& sp, const RngState& rs, const RealD lower,
                    const RealD upper);
API void set_g_rand(Field& sp, const RngState& rs, const RealD center,
                    const RealD sigma);
API void qnorm_field(SelectedPoints& sp, const SelectedPoints& sp1);
API void set_u_rand(SelectedPoints& sp, const PointsSelection& psel,
                    const RngState& rs, const RealD lower, const RealD upper);
API void set_g_rand(SelectedPoints& sp, const PointsSelection& psel,
                    const RngState& rs, const RealD center, const RealD sigma);
API void field_glb_sum(SelectedPoints& sp, const Field& f);
API void field_glb_sum_tslice(SelectedPoints& sp, const Field& f,
                              const Int t_dir);
API void field_glb_max(SelectedPoints& sp, const Field& f);
API void field_glb_min(SelectedPoints& sp, const Field& f);
API void acc_field(Field& f, const SelectedPoints& sp, const Geometry& geo,
                   const PointsSelection& psel);
API void field_glb_sum_tslice(SelectedPoints& sp, const SelectedField& sf,
                              const FieldSelection& fsel, const Int t_dir);
API void acc_field(Field& f, const SelectedField& sf,
                   const FieldSelection& fsel);
API void qnorm_field(SelectedField& f, const SelectedField& f1);
API void set_u_rand(SelectedField& sp, const FieldSelection& fsel,
                    const RngState& rs, const RealD lower, const RealD upper);
API void set_g_rand(SelectedField& sp, const FieldSelection& fsel,
                    const RngState& rs, const RealD center, const RealD sigma);
API void set_selected_points(SelectedPoints& sp, const Field& f,
                             const PointsSelection& psel);
API void set_selected_points(SelectedPoints& sp, const SelectedField& sf,
                             const PointsSelection& psel,
                             const FieldSelection& fsel);
API void set_selected_points(SelectedPoints& sp, const SelectedPoints& sp0,
                             const PointsSelection& psel,
                             const PointsSelection& psel0);
API void set_field_selected(Field& f, const SelectedField& sf,
                            const FieldSelection& fsel);
API void set_field_selected(Field& f, const SelectedPoints& sp,
                            const Geometry& geo, const PointsSelection& psel);
API void set_selected_points(SelectedPoints& sp, const Field& f,
                             const PointsSelection& psel, const Int m);
API void set_field_selected(Field& f, const SelectedPoints& sp,
                            const Geometry& geo, const PointsSelection& psel,
                            const Int multiplicity, const Int m);
API void set_complex_from_double(Field& cf, const Field& sf);
API void set_double_from_complex(Field& sf, const Field& cf);
API void set_abs_from_complex(Field& sf, const Field& cf);
API void set_ratio_double(Field& sf, const Field& sf1, const Field& sf2);
API void less_than_double(Field& sf1, const Field& sf2, const Field& mask);
API void invert_double(Field& sf);
API void multiply_double(Field& sf, const Field& factor);
API void py_field_iadd(Field& f0, const Field& f1);
API void py_field_isub(Field& f0, const Field& f1);
API void py_field_imul_double(Field& f, const RealD factor);
API void py_field_imul_complex(Field& f, const ComplexD& factor);
API void py_field_imul_real_field(Field& f, const Field& f1);
API void py_field_imul_complex_field(Field& f, const Field& f1);
API void py_sfield_isub(SelectedField& f0, const SelectedField& f1);
API void py_sfield_iadd(SelectedField& f0, const SelectedField& f1);
API void py_sfield_imul_double(SelectedField& f, const RealD factor);
API void spoints_iadd_direct(SelectedPoints& x, const SelectedPoints& y);
API void spoints_isub_direct(SelectedPoints& x, const SelectedPoints& y);
API void spoints_imul_direct(SelectedPoints& x, const RealD factor);
API void spoints_imul_direct(SelectedPoints& x, const ComplexD& factor);

// Erased lifecycle operations.  All three families share the dtype validation,
// capability rules and selection/geometry-preservation contract; the
// definitions are out-of-line in lib/field-ops.cpp.  Cheap ops preserve or
// adopt memory types: copy/astype/zeros_like outputs adopt the source type
// (explicit Acc/Both/Cpu preserved; legacy Uvm/Comm fall back to Cpu),
// reinterpret preserves the source memory type, and field_assign preserves
// the initialized destination type or adopts the source type when the
// destination is uninitialized.  Mixed operands are staged on the destination
// execution side.
API Field field_copy(const Field& src);
API SelectedField selected_field_copy(const SelectedField& src);
API SelectedPoints selected_points_copy(const SelectedPoints& src);

API Field field_zeros_like(const Field& src);
API SelectedField selected_field_zeros_like(const SelectedField& src);
API SelectedPoints selected_points_zeros_like(const SelectedPoints& src);

API Field field_reinterpret(const Field& src, const DataType dtype);
API SelectedField field_reinterpret(const SelectedField& src,
                                    const DataType dtype);
API SelectedPoints field_reinterpret(const SelectedPoints& src,
                                     const DataType dtype);

API Field field_astype(const Field& src, const DataType dtype);
API SelectedField field_astype(const SelectedField& src, const DataType dtype);
API SelectedPoints field_astype(const SelectedPoints& src,
                                const DataType dtype);

API Field field_sqrt(const Field& src);
API SelectedField field_sqrt(const SelectedField& src);
API SelectedPoints field_sqrt(const SelectedPoints& src);

// In-place assignment (same dtype only; no implicit conversion).  The nine
// overloads cover every receiver/source family combination.  Memory types are
// preserved (or adopted from the source for an uninitialized destination) and
// mixed operands are staged.
API void field_assign(Field& dst, const Field& src);
API void field_assign(Field& dst, const SelectedField& src);
API void field_assign(Field& dst, const SelectedPoints& src);
API void field_assign(SelectedField& dst, const Field& src);
API void field_assign(SelectedField& dst, const SelectedField& src);
API void field_assign(SelectedField& dst, const SelectedPoints& src);
API void field_assign(SelectedPoints& dst, const Field& src);
API void field_assign(SelectedPoints& dst, const SelectedField& src);
API void field_assign(SelectedPoints& dst, const SelectedPoints& src);

// Generic all-15 element operations.  set_zero preserves the container memory
// type (Both clears both sides; Acc clears the device side).
API void set_zero(Field& f);
API void set_zero(SelectedField& sf);
API void set_zero(SelectedPoints& sp);
API void qswap(Field& f1, Field& f2);
API void qswap(SelectedField& sf1, SelectedField& sf2);
API void qswap(SelectedPoints& sp1, SelectedPoints& sp2);

}  // namespace qlat
