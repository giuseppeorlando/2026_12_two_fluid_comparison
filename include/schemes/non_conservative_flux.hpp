// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2025
//
#pragma once

#include "flux_base.hpp"

namespace samurai {
  /**
   * Implementation of the non-conservative flux
   */
  template<class Field>
  class NonConservativeFlux: public Flux<Field> {
  public:
    using Indices = Flux<Field>::Indices; // Shortcut for the indices storage
    using Number  = Flux<Field>::Number;  // Shortcut for the arithmetic type
    using cfg     = Flux<Field>::cfg;     // Shortcut to specify the type of configuration
                                          // for the flux (nonlinear in this case)

    NonConservativeFlux(const EOS<Number>& EOS_phase1_,
                        const EOS<Number>& EOS_phase2_,
                        const TwoFluidModel model_,
                        const BNClosure BN_closure_); // Constructor which accepts in input
                                                      // the equations of state of the two phases,
                                                      // the model and the closure (used only for BN)

    virtual decltype(make_flux_based_scheme(std::declval<FluxDefinition<cfg>>())) make_flux() override;
    // Compute the flux over all the faces and directions

  private:
    const TwoFluidModel model;      // Two-fluid model
    const BNClosure     BN_closure; // Closure of the Baer-Nunziato model

    void compute_interface_quantities(const Number Y1,
                                      const Number rho1, const Number vel1, const Number p1,
                                      const Number rho2, const Number vel2, const Number p2,
                                      Number& velI, Number& pI, Number& workI) const;
    // Interface velocity, interface pressure and interface work of a state

    void compute_discrete_flux(const FluxValue<cfg>& qL,
                               const FluxValue<cfg>& qR,
                               const std::size_t curr_d,
                               FluxValue<cfg>& F_minus,
                               FluxValue<cfg>& F_plus); // Non-conservative flux
  };

  // Constructor derived from base class
  //
  template<class Field>
  NonConservativeFlux<Field>::NonConservativeFlux(const EOS<Number>& EOS_phase1_,
                                                  const EOS<Number>& EOS_phase2_,
                                                  const TwoFluidModel model_,
                                                  const BNClosure BN_closure_):
    Flux<Field>(EOS_phase1_, EOS_phase2_), model(model_), BN_closure(BN_closure_) {}

  // Interface velocity, interface pressure and interface work of a state
  //
  template<class Field>
  void NonConservativeFlux<Field>::compute_interface_quantities(const Number Y1,
                                                                const Number rho1, const Number vel1, const Number p1,
                                                                const Number rho2, const Number vel2, const Number p2,
                                                                Number& velI, Number& pI, Number& workI) const {
    const auto Y2 = static_cast<Number>(1.0) - Y1;

    if(model == TwoFluidModel::AllTopology) {
      velI  = Y1*vel1 + Y2*vel2;       // Interface velocity
      pI    = Y2*p1 + Y1*p2;           // Interface pressure
      workI = Y1*p2*vel1 + Y2*p1*vel2; // Interface work (different from pI*velI)
    }
    else {
      // Weighting for the interface velocity
      auto beta = static_cast<Number>(1.0); // U1P2
      if(BN_closure == BNClosure::U2P1) {
        beta = static_cast<Number>(0.0);
      }
      else if(BN_closure == BNClosure::AllTopology) {
        beta = Y1;
      }
      velI = beta*vel1 + (static_cast<Number>(1.0) - beta)*vel2; // Interface velocity

      // Weighting for the interface pressure such that the total entropy is conserved
      // (chi = 0 for beta = 1, chi = 1 for beta = 0)
      const auto T1  = this->EOS_phase1.T_value_RhoP(rho1, p1);
      const auto T2  = this->EOS_phase2.T_value_RhoP(rho2, p2);
      const auto chi = (static_cast<Number>(1.0) - beta)*T2/
                       ((static_cast<Number>(1.0) - beta)*T2 + beta*T1);
      pI = chi*p1 + (static_cast<Number>(1.0) - chi)*p2; // Interface pressure

      workI = pI*velI; // Interface work
    }
  }

  // Implementation of a non-conservative flux
  //
  template<class Field>
  void NonConservativeFlux<Field>::compute_discrete_flux(const FluxValue<cfg>& qL,
                                                         const FluxValue<cfg>& qR,
                                                         const std::size_t curr_d,
                                                         FluxValue<cfg>& F_minus,
                                                         FluxValue<cfg>& F_plus) {
    // Zero contribution from continuity equations
    F_minus(Indices::ALPHA1_RHO1_INDEX) = static_cast<Number>(0.0);
    F_minus(Indices::ALPHA2_RHO2_INDEX) = static_cast<Number>(0.0);
    F_plus(Indices::ALPHA1_RHO1_INDEX)  = static_cast<Number>(0.0);
    F_plus(Indices::ALPHA2_RHO2_INDEX)  = static_cast<Number>(0.0);

    // Set to zero momentum contributions. Only curr_d will be overwritten
    for(std::size_t d = 0; d < Field::dim; ++d) {
      F_minus(Indices::ALPHA1_RHO1_U1_INDEX + d) = static_cast<Number>(0.0);
      F_plus(Indices::ALPHA1_RHO1_U1_INDEX + d)  = static_cast<Number>(0.0);
      F_minus(Indices::ALPHA2_RHO2_U2_INDEX + d) = static_cast<Number>(0.0);
      F_plus(Indices::ALPHA2_RHO2_U2_INDEX + d)  = static_cast<Number>(0.0);
    }

    // Left state
    // Pre-fetch variables that will be used several times so as to exploit possible vectorization
    // (as well as to enhance readability)
    const auto alpha1_L = qL(Indices::ALPHA1_INDEX);
    const auto m1_L     = qL(Indices::ALPHA1_RHO1_INDEX);
    const auto m2_L     = qL(Indices::ALPHA2_RHO2_INDEX);
    const auto m1E1_L   = qL(Indices::ALPHA1_RHO1_E1_INDEX);
    const auto m2E2_L   = qL(Indices::ALPHA2_RHO2_E2_INDEX);

    // Interface quantities computed from left state
    const auto inv_m1_L = static_cast<Number>(1.0)/m1_L; // TODO: Add treatment for vanishing volume fraction
    const auto inv_m2_L = static_cast<Number>(1.0)/m2_L; // TODO: Add treatment for vanishing volume fraction

    const auto Y1_L     = m1_L/(m1_L + m2_L);
    const auto vel1_L   = qL(Indices::ALPHA1_RHO1_U1_INDEX + curr_d)*inv_m1_L;
                          // TODO: Add treatment for vanishing volume fraction
    const auto vel2_L   = qL(Indices::ALPHA2_RHO2_U2_INDEX + curr_d)*inv_m2_L;
                          // TODO: Add treatment for vanishing volume fraction

    const auto rho1_L   = m1_L/alpha1_L; // TODO: Add treatment for vanishing volume fraction
    auto e1_L           = m1E1_L*inv_m1_L; // TODO: Add treatment for vanishing volume fraction
    const auto rho2_L   = m2_L/(static_cast<Number>(1.0) - alpha1_L);
                          // TODO: Add treatment for vanishing volume fraction
    auto e2_L           = m2E2_L*inv_m2_L; // TODO: Add treatment for vanishing volume fraction
    for(std::size_t d = 0; d < Field::dim; ++d) {
      e1_L -= static_cast<Number>(0.5)*
              ((qL(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1_L)*
               (qL(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1_L)); // TODO: Add treatment for vanishing volume fraction

      e2_L -= static_cast<Number>(0.5)*
              ((qL(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2_L)*
               (qL(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2_L)); // TODO: Add treatment for vanishing volume fraction
    }
    const auto p1_L = this->EOS_phase1.pres_value_Rhoe(rho1_L, e1_L);
    const auto p2_L = this->EOS_phase2.pres_value_Rhoe(rho2_L, e2_L);

    Number velI_L, pI_L, workI_L;
    compute_interface_quantities(Y1_L, rho1_L, vel1_L, p1_L, rho2_L, vel2_L, p2_L, velI_L, pI_L, workI_L);

    // Right state
    // Pre-fetch variables that will be used several times so as to exploit possible vectorization
    // (as well as to enhance readability)
    const auto alpha1_R = qR(Indices::ALPHA1_INDEX);
    const auto m1_R     = qR(Indices::ALPHA1_RHO1_INDEX);
    const auto m2_R     = qR(Indices::ALPHA2_RHO2_INDEX);
    const auto m1E1_R   = qR(Indices::ALPHA1_RHO1_E1_INDEX);
    const auto m2E2_R   = qR(Indices::ALPHA2_RHO2_E2_INDEX);

    // Interface quantities computed from right state
    const auto inv_m1_R = static_cast<Number>(1.0)/m1_R; // TODO: Add treatment for vanishing volume fraction
    const auto inv_m2_R = static_cast<Number>(1.0)/m2_R; // TODO: Add treatment for vanishing volume fraction

    const auto Y1_R     = m1_R/(m1_R + m2_R);
    const auto vel1_R   = qR(Indices::ALPHA1_RHO1_U1_INDEX + curr_d)*inv_m1_R;
                          // TODO: Add treatment for vanishing volume fraction
    const auto vel2_R   = qR(Indices::ALPHA2_RHO2_U2_INDEX + curr_d)*inv_m2_R;
                          // TODO: Add treatment for vanishing volume fraction

    const auto rho1_R   = m1_R/alpha1_R; // TODO: Add treatment for vanishing volume fraction
    auto e1_R           = m1E1_R*inv_m1_R; // TODO: Add treatment for vanishing volume fraction
    const auto rho2_R   = m2_R/(static_cast<Number>(1.0) - alpha1_R);
                          // TODO: Add treatment for vanishing volume fraction
    auto e2_R           = m2E2_R*inv_m2_R; // TODO: Add treatment for vanishing volume fraction
    for(std::size_t d = 0; d < Field::dim; ++d) {
      e1_R -= static_cast<Number>(0.5)*
              ((qR(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1_R)*
               (qR(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1_R)); // TODO: Add treatment for vanishing volume fraction

      e2_R -= static_cast<Number>(0.5)*
              ((qR(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2_R)*
               (qR(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2_R)); // TODO: Add treatment for vanishing volume fraction
    }
    const auto p1_R = this->EOS_phase1.pres_value_Rhoe(rho1_R, e1_R);
    const auto p2_R = this->EOS_phase2.pres_value_Rhoe(rho2_R, e2_R);

    Number velI_R, pI_R, workI_R;
    compute_interface_quantities(Y1_R, rho1_R, vel1_R, p1_R, rho2_R, vel2_R, p2_R, velI_R, pI_R, workI_R);

    // Build the non conservative flux
    F_minus(Indices::ALPHA1_INDEX) = velI_L*
                                     (static_cast<Number>(0.5)*
                                      (alpha1_L + alpha1_R));
    F_plus(Indices::ALPHA1_INDEX)  = velI_R*
                                     (static_cast<Number>(0.5)*
                                      (alpha1_L + alpha1_R));

    F_minus(Indices::ALPHA1_RHO1_U1_INDEX + curr_d) = -pI_L*
                                                       (static_cast<Number>(0.5)*
                                                        (alpha1_L + alpha1_R));
    F_plus(Indices::ALPHA1_RHO1_U1_INDEX + curr_d)  = -pI_R*
                                                       (static_cast<Number>(0.5)*
                                                        (alpha1_L + alpha1_R));

    F_minus(Indices::ALPHA1_RHO1_E1_INDEX) = -workI_L*
                                              (static_cast<Number>(0.5)*
                                               (alpha1_L + alpha1_R));
    F_plus(Indices::ALPHA1_RHO1_E1_INDEX)  = -workI_R*
                                              (static_cast<Number>(0.5)*
                                               (alpha1_L + alpha1_R));

    F_minus(Indices::ALPHA2_RHO2_U2_INDEX + curr_d) = -F_minus(Indices::ALPHA1_RHO1_U1_INDEX + curr_d);
    F_plus(Indices::ALPHA2_RHO2_U2_INDEX + curr_d)  = -F_plus(Indices::ALPHA1_RHO1_U1_INDEX + curr_d);

    F_minus(Indices::ALPHA2_RHO2_E2_INDEX) = -F_minus(Indices::ALPHA1_RHO1_E1_INDEX);
    F_plus(Indices::ALPHA2_RHO2_E2_INDEX)  = -F_plus(Indices::ALPHA1_RHO1_E1_INDEX);
  }

  // Implement the contribution of the discrete flux for all the dimensions.
  //
  template<class Field>
  decltype(make_flux_based_scheme(std::declval<FluxDefinition<typename NonConservativeFlux<Field>::cfg>>()))
  NonConservativeFlux<Field>::make_flux() {
    FluxDefinition<cfg> non_conservative_flux;

    // Perform the loop over each dimension to compute the flux contribution
    static_for<0, Field::dim>::apply(
      [&](auto integral_constant_d)
         {
           static constexpr int d = decltype(integral_constant_d)::value;

           // Compute now the "discrete" non-conservative flux function
           non_conservative_flux[d].flux_function = [&](FluxValuePair<cfg>& flux,
                                                        const StencilData<cfg>& /*data*/,
                                                        const StencilValues<cfg> field)
                                                        {
                                                          // Extract the states
                                                          const FluxValue<cfg>& qL = field[0];
                                                          const FluxValue<cfg>& qR = field[1];

                                                          FluxValue<cfg> F_minus,
                                                                         F_plus;

                                                          compute_discrete_flux(qL, qR, d, F_minus, F_plus);

                                                          flux[0] = F_minus;
                                                          flux[1] = -F_plus;
                                                        };
        }
    );

    auto scheme = make_flux_based_scheme(non_conservative_flux);
    scheme.set_name(this->get_flux_name());

    return scheme;
  }

} // end of namespace
