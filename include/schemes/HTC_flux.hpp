// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2026
//
#pragma once

#include "flux_base.hpp"

namespace samurai {
  /**
   * Implementation of the scheme of Thomann and Dumbser (J. Sci. Comput. 2023) for the HTC model in conservative form
   * (1D, without thermal impulses), with state
   * q = (alpha1, alpha1 rho1, rho V, alpha1 rho1 s1, alpha2 rho2, w, alpha2 rho2 s2):
   * - central flux, optionally with the Abgrall correction F = F_central - alpha Delta(p),
   *   where p = dE/dq is the main field;
   * - non-conservative product V d_x(alpha1) with the midpoint rule (1/2) V(q_bar) Delta(alpha1);
   * - Rusanov viscosity on the conserved variables;
   * - entropy productions Y_k/T_k (lambda/4) Delta(q).Delta(p), which balance the energy dissipated by the viscosity.
   * The left and right cells of a face receive different contributions, so that the flux is of non-conservative type.
   * With the model AllTopology_HTC the same scheme is applied to the all-topology model written in the same variables:
   * - the entropies are transported with the phase velocities, with fluxes alpha_k rho_k s_k u_k;
   * - the relative velocity equation contains the non-conservative product s1 d_x(T1) - s2 d_x(T2), discretized
   *   with the midpoint rule (1/2) (s1(q_bar) Delta(T1) - s2(q_bar) Delta(T2));
   * - the energy flux is sum_k u_k (alpha_k rho_k E_k + alpha_k p_k), without the artificial heat flux of HTC;
   * - the wave speed is max_k(|u_k| + c_k).
   */
  template<class Field>
  class HTCFlux: public Flux<Field> {
  public:
    using Indices = Flux<Field>::Indices; // Shortcut for the indices storage
    using Number  = Flux<Field>::Number;  // Shortcut for the arithmetic type
    using cfg     = Flux<Field>::cfg;     // Shortcut to specify the type of configuration
                                          // for the flux (nonlinear in this case)

    HTCFlux(const EOS<Number>& EOS_phase1_,
            const EOS<Number>& EOS_phase2_,
            const TwoFluidModel model_,
            const bool abgrall_correction_); // Constructor which accepts in input
                                             // the equations of state of the two phases,
                                             // the model (HTC or AllTopology_HTC)
                                             // and whether to apply the Abgrall correction

    virtual decltype(make_flux_based_scheme(std::declval<FluxDefinition<cfg>>())) make_flux() override;
    // Compute the flux over all the faces and directions

  private:
    const bool abgrall_correction; // Apply the Abgrall correction (discrete conservation of the total energy)

    void evaluate_HTC_quantities(const FluxValue<cfg>& q,
                                 FluxValue<cfg>& f,
                                 FluxValue<cfg>& main_field,
                                 Number& energy_flux,
                                 Number& Y1,
                                 Number& T1,
                                 Number& T2,
                                 Number& lambda) const;
    // Physical flux, main field, energy flux, mass fraction, temperatures
    // and maximum wave speed of a state

    void compute_discrete_flux(const FluxValue<cfg>& qL,
                               const FluxValue<cfg>& qR,
                               FluxValue<cfg>& F_minus,
                               FluxValue<cfg>& F_plus); // Flux seen by the left and by the right cell of the face
  };

  // Constructor derived from base class
  //
  template<class Field>
  HTCFlux<Field>::HTCFlux(const EOS<Number>& EOS_phase1_,
                          const EOS<Number>& EOS_phase2_,
                          const TwoFluidModel model_,
                          const bool abgrall_correction_):
    Flux<Field>(EOS_phase1_, EOS_phase2_, model_), abgrall_correction(abgrall_correction_) {
      assert(uses_HTC_variables(model_));
    }

  // Physical flux, main field and energy flux of a state
  //
  template<class Field>
  void HTCFlux<Field>::evaluate_HTC_quantities(const FluxValue<cfg>& q,
                                               FluxValue<cfg>& f,
                                               FluxValue<cfg>& main_field,
                                               Number& energy_flux,
                                               Number& Y1,
                                               Number& T1,
                                               Number& T2,
                                               Number& lambda) const {
    // Pre-fetch the conserved variables
    const auto alpha1 = q(Indices::ALPHA1_INDEX);
    const auto m1     = q(Indices::ALPHA1_RHO1_INDEX);
    const auto rhoV   = q(Indices::RHO_V_INDEX);
    const auto sigma1 = q(Indices::ALPHA1_RHO1_S1_INDEX);
    const auto m2     = q(Indices::ALPHA2_RHO2_INDEX);
    const auto w      = q(Indices::W_INDEX);
    const auto sigma2 = q(Indices::ALPHA2_RHO2_S2_INDEX);

    // Mixture quantities
    const auto rho     = m1 + m2;
    const auto inv_rho = static_cast<Number>(1.0)/rho;
    Y1                 = m1*inv_rho;
    const auto Y2      = static_cast<Number>(1.0) - Y1;
    const auto V       = rhoV*inv_rho;
    const auto vel1    = V + Y2*w; // u1 = V + Y2 w
    const auto vel2    = V - Y1*w; // u2 = V - Y1 w

    // Phase 1
    const auto rho1 = m1/alpha1;   // TODO: Add treatment for vanishing volume fraction
    const auto s1   = sigma1/m1;   // TODO: Add treatment for vanishing volume fraction
    const auto p1   = this->EOS_phase1.pres_value_Rhos(rho1, s1);
    T1              = this->EOS_phase1.T_value_RhoP(rho1, p1);
    const auto e1   = this->EOS_phase1.e_value_RhoP(rho1, p1);
    const auto mu1  = e1 + p1/rho1 - T1*s1; // chemical potential

    // Phase 2
    const auto alpha2 = static_cast<Number>(1.0) - alpha1;
    const auto rho2   = m2/alpha2; // TODO: Add treatment for vanishing volume fraction
    const auto s2     = sigma2/m2; // TODO: Add treatment for vanishing volume fraction
    const auto p2     = this->EOS_phase2.pres_value_Rhos(rho2, s2);
    T2                = this->EOS_phase2.T_value_RhoP(rho2, p2);
    const auto e2     = this->EOS_phase2.e_value_RhoP(rho2, p2);
    const auto mu2    = e2 + p2/rho2 - T2*s2; // chemical potential

    // Auxiliary quantities
    const auto p   = alpha1*p1 + alpha2*p2;
    const auto Ew  = Y1*Y2*w;                                                    // dE/dw divided by rho
    const auto Ec1 = mu1 - mu2 + (static_cast<Number>(1.0) - static_cast<Number>(2.0)*Y1)*
                                 static_cast<Number>(0.5)*w*w;                   // dE/dc1 divided by rho

    // Physical flux (the non-conservative products are treated separately); the entropies are transported
    // with V (HTC) or with u_k (AllTopology_HTC)
    const bool all_topology = (this->model == TwoFluidModel::AllTopology_HTC);
    f(Indices::ALPHA1_INDEX)         = static_cast<Number>(0.0);
    f(Indices::ALPHA1_RHO1_INDEX)    = m1*vel1;
    f(Indices::RHO_V_INDEX)          = rhoV*V + p + rho*w*Ew;
    f(Indices::ALPHA1_RHO1_S1_INDEX) = sigma1*(all_topology ? vel1 : V);
    f(Indices::ALPHA2_RHO2_INDEX)    = m2*vel2;
    f(Indices::W_INDEX)              = V*w + Ec1;
    f(Indices::ALPHA2_RHO2_S2_INDEX) = sigma2*(all_topology ? vel2 : V);

    // Main field p = dE/dq, with E = m1 e1 + m2 e2 + rho V^2/2 + rho Y1 Y2 w^2/2
    main_field(Indices::ALPHA1_INDEX)         = p2 - p1;
    main_field(Indices::ALPHA1_RHO1_INDEX)    = mu1 - static_cast<Number>(0.5)*V*V + static_cast<Number>(0.5)*Y2*Y2*w*w;
    main_field(Indices::RHO_V_INDEX)          = V;
    main_field(Indices::ALPHA1_RHO1_S1_INDEX) = T1;
    main_field(Indices::ALPHA2_RHO2_INDEX)    = mu2 - static_cast<Number>(0.5)*V*V + static_cast<Number>(0.5)*Y1*Y1*w*w;
    main_field(Indices::W_INDEX)              = rho*Ew;
    main_field(Indices::ALPHA2_RHO2_S2_INDEX) = T2;

    // Energy flux (Thomann and Dumbser, eq. (7)); for the all-topology model the artificial heat flux
    // -rho Y1 Y2 w (T1 s1 - T2 s2) is removed, so that the energy flux is sum_k u_k (alpha_k rho_k E_k + alpha_k p_k)
    const auto E = m1*e1 + m2*e2 + static_cast<Number>(0.5)*rhoV*V + static_cast<Number>(0.5)*rho*w*Ew;
    energy_flux  = V*(E + p) + rho*V*w*Ew + rho*Ec1*Ew;
    if(all_topology) {
      energy_flux += rho*Ew*(T1*s1 - T2*s2); // rho Y1 Y2 w (T1 s1 - T2 s2)
    }

    // Maximum wave speed
    if(all_topology) {
      lambda = std::max(std::abs(vel1) + this->EOS_phase1.c_value_RhoP(rho1, p1),
                        std::abs(vel2) + this->EOS_phase2.c_value_RhoP(rho2, p2));
    }
    else {
      lambda = std::abs(V) + std::abs(w) +
               HTC_fast_speed(this->EOS_phase1, this->EOS_phase2, Y1, rho1, p1, s1, rho2, p2, s2);
    }
  }

  // Implementation of the flux for the left and the right cell of a face
  //
  template<class Field>
  void HTCFlux<Field>::compute_discrete_flux(const FluxValue<cfg>& qL,
                                             const FluxValue<cfg>& qR,
                                             FluxValue<cfg>& F_minus,
                                             FluxValue<cfg>& F_plus) {
    // Quantities of the left state
    FluxValue<cfg> f_L, main_field_L;
    Number energy_flux_L, Y1_L, T1_L, T2_L, lambda_L;
    evaluate_HTC_quantities(qL, f_L, main_field_L, energy_flux_L, Y1_L, T1_L, T2_L, lambda_L);

    // Quantities of the right state
    FluxValue<cfg> f_R, main_field_R;
    Number energy_flux_R, Y1_R, T1_R, T2_R, lambda_R;
    evaluate_HTC_quantities(qR, f_R, main_field_R, energy_flux_R, Y1_R, T1_R, T2_R, lambda_R);

    // Jumps and central flux
    const FluxValue<cfg> delta_q          = qR - qL;
    const FluxValue<cfg> delta_main_field = main_field_R - main_field_L;
    FluxValue<cfg> F_face                 = static_cast<Number>(0.5)*(f_L + f_R);

    // Non-conservative product V d_x(alpha1): midpoint rule D = (1/2) B(q_bar) Delta(q), with q_bar = (qL + qR)/2,
    // the same for the left and the right cell (Thomann and Dumbser, J. Sci. Comput. 2023)
    const auto V_bar = (qL(Indices::RHO_V_INDEX) + qR(Indices::RHO_V_INDEX))/
                       (qL(Indices::ALPHA1_RHO1_INDEX) + qL(Indices::ALPHA2_RHO2_INDEX) +
                        qR(Indices::ALPHA1_RHO1_INDEX) + qR(Indices::ALPHA2_RHO2_INDEX)); // V(q_bar)
    FluxValue<cfg> D_minus, D_plus;
    D_minus.fill(static_cast<Number>(0.0));
    D_minus(Indices::ALPHA1_INDEX) = V_bar*static_cast<Number>(0.5)*delta_q(Indices::ALPHA1_INDEX);

    // Non-conservative product s1 d_x(T1) - s2 d_x(T2) of the all-topology model in the relative velocity equation,
    // with the same midpoint rule (T_k is the component of the main field associated with alpha_k rho_k s_k)
    if(this->model == TwoFluidModel::AllTopology_HTC) {
      const auto s1_bar = (qL(Indices::ALPHA1_RHO1_S1_INDEX) + qR(Indices::ALPHA1_RHO1_S1_INDEX))/
                          (qL(Indices::ALPHA1_RHO1_INDEX) + qR(Indices::ALPHA1_RHO1_INDEX)); // s1(q_bar)
      const auto s2_bar = (qL(Indices::ALPHA2_RHO2_S2_INDEX) + qR(Indices::ALPHA2_RHO2_S2_INDEX))/
                          (qL(Indices::ALPHA2_RHO2_INDEX) + qR(Indices::ALPHA2_RHO2_INDEX)); // s2(q_bar)
      D_minus(Indices::W_INDEX) = static_cast<Number>(0.5)*(s1_bar*(T1_R - T1_L) - s2_bar*(T2_R - T2_L));
    }
    D_plus = D_minus;

    // Abgrall correction: F_face - alpha Delta(p), with alpha such that
    // p_L.(F - f_L + D_minus) + p_R.(f_R - F + D_plus) = Delta(energy flux)
    if(abgrall_correction) {
      Number pf_L     = static_cast<Number>(0.0); // p_L.f_L
      Number pf_R     = static_cast<Number>(0.0); // p_R.f_R
      Number dp_F     = static_cast<Number>(0.0); // Delta(p).F_central
      Number pD       = static_cast<Number>(0.0); // p_L.D_minus + p_R.D_plus
      Number dp_dp    = static_cast<Number>(0.0); // Delta(p).Delta(p)
      Number p_p      = static_cast<Number>(0.0); // p_L.p_L + p_R.p_R (reference scale)
      for(std::size_t comp = 0; comp < Field::n_comp; ++comp) {
        pf_L  += main_field_L(comp)*f_L(comp);
        pf_R  += main_field_R(comp)*f_R(comp);
        dp_F  += delta_main_field(comp)*F_face(comp);
        pD    += main_field_L(comp)*D_minus(comp) + main_field_R(comp)*D_plus(comp);
        dp_dp += delta_main_field(comp)*delta_main_field(comp);
        p_p   += main_field_L(comp)*main_field_L(comp) + main_field_R(comp)*main_field_R(comp);
      }
      // No correction for (almost) uniform states, where the residual is only round-off
      if(dp_dp > static_cast<Number>(1e-20)*p_p) {
        const auto alpha_LR = ((energy_flux_R - energy_flux_L) - (pf_R - pf_L) + dp_F - pD)/dp_dp;
        F_face -= alpha_LR*delta_main_field;
      }
    }

    // Rusanov viscosity
    const auto lambda = std::max(lambda_L, lambda_R);
    F_face -= static_cast<Number>(0.5)*lambda*delta_q;

    // Entropy productions: the energy dissipated by the viscosity, (lambda/2) Delta(q).Delta(p),
    // is given back half to each cell, split between the phases with weights Y_k/T_k
    Number dq_dp = static_cast<Number>(0.0);
    for(std::size_t comp = 0; comp < Field::n_comp; ++comp) {
      dq_dp += delta_q(comp)*delta_main_field(comp);
    }
    const auto production = static_cast<Number>(0.25)*lambda*dq_dp;

    // Flux seen by the left cell (its update is -F_minus/dx)
    F_minus = F_face + D_minus;
    F_minus(Indices::ALPHA1_RHO1_S1_INDEX) -= production*Y1_L/T1_L;
    F_minus(Indices::ALPHA2_RHO2_S2_INDEX) -= production*(static_cast<Number>(1.0) - Y1_L)/T2_L;

    // Flux seen by the right cell (its update is +F_plus/dx)
    F_plus = F_face - D_plus;
    F_plus(Indices::ALPHA1_RHO1_S1_INDEX) += production*Y1_R/T1_R;
    F_plus(Indices::ALPHA2_RHO2_S2_INDEX) += production*(static_cast<Number>(1.0) - Y1_R)/T2_R;
  }

  // Implement the contribution of the discrete flux for all the dimensions.
  //
  template<class Field>
  decltype(make_flux_based_scheme(std::declval<FluxDefinition<typename HTCFlux<Field>::cfg>>()))
  HTCFlux<Field>::make_flux() {
    FluxDefinition<cfg> HTC_flux;

    // Perform the loop over each dimension to compute the flux contribution (the model is implemented only in 1D)
    static_for<0, Field::dim>::apply(
      [&](auto integral_constant_d)
         {
           static constexpr int d = decltype(integral_constant_d)::value;

           // Compute now the "discrete" flux function
           HTC_flux[d].flux_function = [&](FluxValuePair<cfg>& flux,
                                           const StencilData<cfg>& /*data*/,
                                           const StencilValues<cfg> field)
                                           {
                                             // Extract the states
                                             #ifdef ORDER_2
                                               const FluxValue<cfg>& qL = field[1];
                                               const FluxValue<cfg>& qR = field[2];
                                             #else
                                               const FluxValue<cfg>& qL = field[0];
                                               const FluxValue<cfg>& qR = field[1];
                                             #endif

                                             FluxValue<cfg> F_minus,
                                                            F_plus;

                                             compute_discrete_flux(qL, qR, F_minus, F_plus);

                                             flux[0] = F_minus;
                                             flux[1] = -F_plus;
                                           };
        }
    );

    auto scheme = make_flux_based_scheme(HTC_flux);
    scheme.set_name(this->get_flux_name());

    return scheme;
  }

} // end of namespace
