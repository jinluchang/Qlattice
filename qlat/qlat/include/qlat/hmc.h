#pragma once

#include <qlat/gauge-action.h>
#include <qlat/qcd-smear.h>
#include <qlat/qcd-topology.h>
#include <qlat/qcd-utils.h>
#include <qlat/qcd.h>
#include <qlat/scalar-action.h>

#include <cmath>
#include <sstream>
#include <string>

namespace qlat
{  //

struct API GaugeMomentum : FieldM<ColorMatrix, 4> {
};

bool metropolis_accept(RealD& accept_prob, const RealD delta_h, const Int traj,
                       const RngState& rs_);

void set_rand_gauge_momentum(GaugeMomentum& gm, const RealD sigma,
                             const RngState& rs);

void set_rand_gauge_momentum(GaugeMomentum& gm, const FieldT<RealD>& mf,
                             const RngState& rs);

RealD gm_hamilton_node(const GaugeMomentum& gm);

RealD gm_hamilton_node(const GaugeMomentum& gm, const FieldT<RealD>& mf);

RealD gf_sum_re_tr_plaq_node_no_comm(const GaugeField& gf);

RealD gf_sum_re_tr_rect_node_no_comm(const GaugeField& gf);

RealD gf_hamilton_node_no_comm(const GaugeField& gf, const GaugeAction& ga);

RealD gf_hamilton_node(const GaugeField& gf, const GaugeAction& ga);

RealD gf_hamilton(const GaugeField& gf, const GaugeAction& ga);

void gf_evolve(GaugeField& gf, const GaugeMomentum& gm, const RealD step_size);

void gf_evolve_dual(GaugeField& gf, const GaugeMomentum& gm_dual,
                    const RealD step_size);

void gf_evolve(GaugeField& gf, const GaugeMomentum& gm, const FieldT<RealD>& mf,
               const RealD step_size);

void gf_evolve_dual(GaugeField& gf, const GaugeMomentum& gm_dual,
                    const FieldT<RealD>& mf_dual, const RealD step_size);

void set_gm_force_no_comm(GaugeMomentum& gm_force, const GaugeField& gf,
                          const GaugeAction& ga);

void field_color_matrix_exp(FieldT<ColorMatrix>& fc,
                            const FieldT<ColorMatrix>& fc1,
                            const ComplexD coef);

void field_color_matrix_mul(FieldT<ColorMatrix>& fc,
                            const FieldT<ColorMatrix>& fc1,
                            const FieldT<ColorMatrix>& fc2);

void set_gm_force(GaugeMomentum& gm_force, const GaugeField& gf,
                  const GaugeAction& ga);

void gm_apply_gauge_transformation(GaugeMomentum& gm, const GaugeMomentum& gm0,
                                   const GaugeTransform& gt,
                                   const bool is_dagger = false);
// gm can be the same as gm0
// gm[x, mu] <- gt[x] * gm0[x, mu] * gt[x]^dagger  (is_dagger:
// gt[x]^dagger * gm0[x, mu] * gt[x])
// No shift in mu and no communication: gf_evolve left-multiplies
// exp(step_size * P) at the same site, so the momentum conjugates at x.
// Do NOT use on a `_dual` momentum (right-multiplication, lives at x + mu).

void set_gm_force_dual(GaugeMomentum& gm_force_dual, const GaugeField& gf,
                       const GaugeMomentum& gm_force);

RealD project_gauge_transform(GaugeMomentum& gm, GaugeMomentum& gm_dual,
                              const FieldT<RealD>& mf,
                              const FieldT<RealD>& mf_dual);

void set_gauge_transform_momentum(GaugeMomentum& gm, GaugeMomentum& gm_dual,
                                  const FieldT<ColorMatrix>& gtm);

void dot_gauge_momentum(FieldT<RealD>& f, const GaugeMomentum& gm1,
                        const GaugeMomentum& gm2);

void set_anti_hermitian_matrix_from_basis(FieldT<ColorMatrix>& fc,
                                          const FieldT<RealD>& basis);

void set_basis_from_anti_hermitian_matrix(FieldT<RealD>& basis,
                                          const FieldT<ColorMatrix>& fc);

// Erased handle overloads.
inline void set_rand_gauge_momentum(Field& gm, const RealD sigma,
                                    const RngState& rs)
{
  set_rand_gauge_momentum(
      reinterpret_cast<GaugeMomentum&>(gm.as_typed<ColorMatrix>()), sigma, rs);
}

inline void set_rand_gauge_momentum(Field& gm, const Field& mf,
                                    const RngState& rs)
{
  set_rand_gauge_momentum(
      reinterpret_cast<GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
      mf.as_typed<RealD>(), rs);
}

inline RealD gm_hamilton_node(const Field& gm)
{
  return gm_hamilton_node(
      reinterpret_cast<const GaugeMomentum&>(gm.as_typed<ColorMatrix>()));
}

inline RealD gm_hamilton_node(const Field& gm, const Field& mf)
{
  return gm_hamilton_node(
      reinterpret_cast<const GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
      mf.as_typed<RealD>());
}

inline RealD gf_hamilton_node(const Field& gf, const GaugeAction& ga)
{
  return gf_hamilton_node(
      reinterpret_cast<const GaugeField&>(gf.as_typed<ColorMatrix>()), ga);
}

inline void gf_evolve(Field& gf, const Field& gm, const RealD step_size)
{
  gf_evolve(reinterpret_cast<GaugeField&>(gf.as_typed<ColorMatrix>()),
            reinterpret_cast<const GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
            step_size);
}

inline void gf_evolve_dual(Field& gf, const Field& gm_dual,
                           const RealD step_size)
{
  gf_evolve_dual(
      reinterpret_cast<GaugeField&>(gf.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeMomentum&>(gm_dual.as_typed<ColorMatrix>()),
      step_size);
}

inline void gf_evolve(Field& gf, const Field& gm, const Field& mf,
                      const RealD step_size)
{
  gf_evolve(reinterpret_cast<GaugeField&>(gf.as_typed<ColorMatrix>()),
            reinterpret_cast<const GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
            mf.as_typed<RealD>(), step_size);
}

inline void gf_evolve_dual(Field& gf, const Field& gm_dual,
                           const Field& mf_dual, const RealD step_size)
{
  gf_evolve_dual(
      reinterpret_cast<GaugeField&>(gf.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeMomentum&>(gm_dual.as_typed<ColorMatrix>()),
      mf_dual.as_typed<RealD>(), step_size);
}

inline void field_color_matrix_exp(Field& fc, const Field& fc1,
                                   const ComplexD coef)
{
  field_color_matrix_exp(fc.as_typed<ColorMatrix>(),
                         fc1.as_typed<ColorMatrix>(), coef);
}

inline void field_color_matrix_mul(Field& fc, const Field& fc1,
                                   const Field& fc2)
{
  field_color_matrix_mul(fc.as_typed<ColorMatrix>(),
                         fc1.as_typed<ColorMatrix>(),
                         fc2.as_typed<ColorMatrix>());
}

inline void set_gm_force(Field& gm_force, const Field& gf,
                         const GaugeAction& ga)
{
  set_gm_force(
      reinterpret_cast<GaugeMomentum&>(gm_force.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeField&>(gf.as_typed<ColorMatrix>()), ga);
}

inline void gm_apply_gauge_transformation(Field& gm, const Field& gm0,
                                          const Field& gt, const bool is_dagger)
{
  gm_apply_gauge_transformation(
      reinterpret_cast<GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeMomentum&>(gm0.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeTransform&>(gt.as_typed<ColorMatrix>()),
      is_dagger);
}

inline void set_gm_force_dual(Field& gm_force_dual, const Field& gf,
                              const Field& gm_force)
{
  set_gm_force_dual(
      reinterpret_cast<GaugeMomentum&>(gm_force_dual.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeField&>(gf.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeMomentum&>(gm_force.as_typed<ColorMatrix>()));
}

inline RealD project_gauge_transform(Field& gm, Field& gm_dual, const Field& mf,
                                     const Field& mf_dual)
{
  return project_gauge_transform(
      reinterpret_cast<GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
      reinterpret_cast<GaugeMomentum&>(gm_dual.as_typed<ColorMatrix>()),
      mf.as_typed<RealD>(), mf_dual.as_typed<RealD>());
}

inline void set_gauge_transform_momentum(Field& gm, Field& gm_dual,
                                         const Field& gtm)
{
  set_gauge_transform_momentum(
      reinterpret_cast<GaugeMomentum&>(gm.as_typed<ColorMatrix>()),
      reinterpret_cast<GaugeMomentum&>(gm_dual.as_typed<ColorMatrix>()),
      gtm.as_typed<ColorMatrix>());
}

inline void dot_gauge_momentum(Field& f, const Field& gm1, const Field& gm2)
{
  dot_gauge_momentum(
      f.as_typed<RealD>(),
      reinterpret_cast<const GaugeMomentum&>(gm1.as_typed<ColorMatrix>()),
      reinterpret_cast<const GaugeMomentum&>(gm2.as_typed<ColorMatrix>()));
}

inline void set_anti_hermitian_matrix_from_basis(Field& fc, const Field& basis)
{
  set_anti_hermitian_matrix_from_basis(fc.as_typed<ColorMatrix>(),
                                       basis.as_typed<RealD>());
}

inline void set_basis_from_anti_hermitian_matrix(Field& basis, const Field& fc)
{
  set_basis_from_anti_hermitian_matrix(basis.as_typed<RealD>(),
                                       fc.as_typed<ColorMatrix>());
}

// -------------------

}  // namespace qlat
