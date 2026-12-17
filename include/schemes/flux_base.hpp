// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2025
//
#pragma once

#include <samurai/schemes/fv.hpp>

#include "../utilities.hpp"
#include "../eos.hpp"

//#define ORDER_2

namespace samurai {
  /**
   * Stencil size of the numerical fluxes. It is defined outside the Flux class
   * so that it can be employed also elsewhere.
   */
  #ifdef ORDER_2
    inline static constexpr std::size_t flux_stencil_size = 4;
  #else
    inline static constexpr std::size_t flux_stencil_size = 2;
  #endif

  #ifdef ORDER_2
    /**
     * Set of primitive variables employed for the reconstruction:
     * Density -> (alpha1, rho1, u1, p1, rho2, u2, p2)
     * Entropy -> (alpha1, s1, u1, p1, s2, u2, p2) (Crouzet et al., ESAIM Proc. 2013)
     */
    enum class ReconstructionVariables {Density, Entropy};
  #endif

  /**
   * Two-fluid model:
   * AllTopology -> uI = Y1 u1 + Y2 u2, pI = Y2 p1 + Y1 p2, interface work (pu)I = Y1 p2 u1 + Y2 p1 u2
   *                (Haegeman et al., Proc. R. Soc. A 2026)
   * BN          -> Baer-Nunziato model, with interface work pI*uI and closure given by BNClosure
   * HTC_BN      -> HTC model in BN form (Ferrari et al., JCP 2025, eq. (70)): uI = Y1 u1 + Y2 u2, pI = Y2 p1 + Y1 p2,
   *                force f = rho Y1 Y2 (s1 grad(T1) - s2 grad(T2)) in the momentum equations (it can be switched off)
   *                and entropies alpha_k rho_k s_k transported with the mixture velocity (1D only)
   * HTC_BN_Energy -> same model with the phase total energies alpha_k rho_k E_k instead of the entropies, with sources
   *                  +-((pu)I d_x(alpha1) + u_k f + T_k d_x(rho Y1 Y2 w s_k)) (1D only,
   *                  see NOTES/two_fluid_models.tex, Section 'Energy formulations of the HTC model in BN form')
   * HTC         -> HTC model in conservative form (Thomann and Dumbser, J. Sci. Comput. 2023, no thermal impulses),
   *                with state (alpha1, alpha1 rho1, rho V, alpha1 rho1 s1, alpha2 rho2, w, alpha2 rho2 s2)
   *                and the scheme of the same paper, with or without the Abgrall correction (1D only)
   * AllTopology_HTC -> all-topology model in the variables of the HTC model in conservative form, solved with the
   *                    scheme of Thomann and Dumbser: the entropies alpha_k rho_k s_k are transported with u_k and the
   *                    relative velocity equation contains the non-conservative product s1 d_x(T1) - s2 d_x(T2)
   *                    (1D only)
   */
  enum class TwoFluidModel {AllTopology, BN, HTC_BN, HTC_BN_Energy, HTC, AllTopology_HTC};

  /**
   * The state is (alpha1, alpha1 rho1, rho V, alpha1 rho1 s1, alpha2 rho2, w, alpha2 rho2 s2) (HTC and AllTopology_HTC)
   */
  inline bool uses_HTC_variables(const TwoFluidModel model) {
    return model == TwoFluidModel::HTC || model == TwoFluidModel::AllTopology_HTC;
  }

  /**
   * Closure of the Baer-Nunziato model, uI = beta u1 + (1 - beta) u2, pI = chi p1 + (1 - chi) p2,
   * with chi such that the total entropy is conserved:
   * U1P2        -> beta = 1 (uI = u1, pI = p2)
   * U2P1        -> beta = 0 (uI = u2, pI = p1)
   * AllTopology -> beta = Y1 (uI = Y1 u1 + Y2 u2, pI depending on the temperatures)
   */
  enum class BNClosure {U1P2, U2P1, AllTopology};

  /**
   * Fast wave speed (relative to V) of the HTC models at w = 0: square root of the largest eigenvalue of the 2x2 matrix
   * [[Y1 c1^2 + Y2 c2^2, sqrt(Y1 Y2) (X1 - X2)], [sqrt(Y1 Y2) (X1 - X2), Y2 ch1^2 + Y1 ch2^2]],
   * with X_k = c_k^2 - P_k s_k/rho_k, ch_k^2 = c_k^2 - 2 P_k s_k/rho_k + S_k s_k^2, P_k = dp_k/ds_k, S_k = dT_k/ds_k
   * (see NOTES/two_fluid_models.tex, Section 'Hyperbolicity of the HTC model in BN form').
   * It depends on the entropy constants and it can be much larger than the speeds of sound.
   */
  template<typename Number>
  Number HTC_fast_speed(const EOS<Number>& EOS_phase1, const EOS<Number>& EOS_phase2, const Number Y1,
                        const Number rho1, const Number p1, const Number s1,
                        const Number rho2, const Number p2, const Number s2) {
    const auto Y2 = static_cast<Number>(1.0) - Y1;

    // Phase 1
    const auto c1_sq = EOS_phase1.c_value_RhoP(rho1, p1)*EOS_phase1.c_value_RhoP(rho1, p1);
    const auto P1    = EOS_phase1.dP_ds_rho(rho1, p1);
    const auto S1    = EOS_phase1.dT_ds_rho(rho1, p1);
    const auto X1    = c1_sq - P1*s1/rho1;                                         // dp1/drho1 at fixed rho1 s1
    const auto ch1   = c1_sq - static_cast<Number>(2.0)*P1*s1/rho1 + S1*s1*s1; // rho1 dmu1/drho1 at fixed rho1 s1

    // Phase 2
    const auto c2_sq = EOS_phase2.c_value_RhoP(rho2, p2)*EOS_phase2.c_value_RhoP(rho2, p2);
    const auto P2    = EOS_phase2.dP_ds_rho(rho2, p2);
    const auto S2    = EOS_phase2.dT_ds_rho(rho2, p2);
    const auto X2    = c2_sq - P2*s2/rho2;                                         // dp2/drho2 at fixed rho2 s2
    const auto ch2   = c2_sq - static_cast<Number>(2.0)*P2*s2/rho2 + S2*s2*s2; // rho2 dmu2/drho2 at fixed rho2 s2

    // Largest eigenvalue of the 2x2 symmetric matrix
    const auto A11 = Y1*c1_sq + Y2*c2_sq;
    const auto A22 = Y2*ch1 + Y1*ch2;
    const auto A12 = X1 - X2; // without the factor sqrt(Y1 Y2)

    return std::sqrt(static_cast<Number>(0.5)*(A11 + A22) +
                     std::sqrt(static_cast<Number>(0.25)*(A11 - A22)*(A11 - A22) + Y1*Y2*A12*A12));
  }

  /**
   * Generic class to compute the flux between a left and right state
   */
  template<class Field>
  class Flux {
  public:
    // Definitions and sanity checks
    using Indices = Utilities::EquationData<Field::dim>;
    static_assert(Field::n_comp == Indices::NVARS, "The number of elements in the state does not correspond to the number of equations");
    static constexpr std::size_t stencil_size = flux_stencil_size;

    using cfg = FluxConfig<SchemeType::NonLinear, stencil_size, Field, Field>;

    using Number = typename Field::value_type; // Shortcut for the arithmetic type

    Flux(const EOS<Number>& EOS_phase1_,
         const EOS<Number>& EOS_phase2_,
         const TwoFluidModel model_ = TwoFluidModel::AllTopology); // Constructor which accepts in input
                                                                    // the equations of state of the two phases
                                                                    // and the two-fluid model

    virtual ~Flux() {} // Virtual destructor (because pure virtual class)

    inline void set_flux_name(const std::string& flux_name_); // Set the name of the numerical flux

    inline std::string get_flux_name() const; // Get the name of the numerical flux

    #ifdef ORDER_2
      inline void set_reconstruction_variables(const ReconstructionVariables recon_vars_);
      // Set the primitive variables employed for the reconstruction
    #endif

    virtual decltype(make_flux_based_scheme(std::declval<FluxDefinition<cfg>>())) make_flux() = 0;
    // Compute the flux over all the faces and directions

  protected:
    const EOS<Number>& EOS_phase1; // Pass it by reference because pure virtual (not so nice, maybe moving to pointers)
    const EOS<Number>& EOS_phase2; // Pass it by reference because pure virtual (not so nice, maybe moving to pointers)

    const TwoFluidModel model; // Two-fluid model (for HTC_BN the slots of the energies store the entropies)

    FluxValue<cfg> evaluate_continuous_flux(const FluxValue<cfg>& q,
                                            const std::size_t curr_d); // Evaluate the 'continuous' flux for the state q
                                                                       // along direction curr_d

    #ifdef ORDER_2
      FluxValue<cfg> cons2prim(const FluxValue<cfg>& cons) const; // Conversion from conserved to primitive variables

      FluxValue<cfg> prim2cons(const FluxValue<cfg>& prim) const; // Conversion from primitive to conserved variables

      ReconstructionVariables recon_vars = ReconstructionVariables::Density; // Primitive variables
                                                                              // employed for the reconstruction
    #endif

  private:
    std::string flux_name; // Name of the numerical flux
  };

  // Class constructor in order to be able to work with the equation of state
  //
  template<class Field>
  Flux<Field>::Flux(const EOS<Number>& EOS_phase1_,
                    const EOS<Number>& EOS_phase2_,
                    const TwoFluidModel model_):
    EOS_phase1(EOS_phase1_), EOS_phase2(EOS_phase2_), model(model_) {}

  // Set the name of the numerical flux
  //
  template<class Field>
  inline void Flux<Field>::set_flux_name(const std::string& flux_name_) {
    flux_name = flux_name_;
  }

  // Get the name of the numerical flux
  //
  template<class Field>
  inline std::string Flux<Field>::get_flux_name() const {
    return flux_name;
  }

  // Evaluate the 'continuous flux' along direction 'curr_d'
  //
  template<class Field>
  FluxValue<typename Flux<Field>::cfg>
  Flux<Field>::evaluate_continuous_flux(const FluxValue<cfg>& q,
                                        const std::size_t curr_d) {
    // Sanity check in terms of dimensions
    assert(curr_d < Field::dim);

    // Initialize with the state
    FluxValue<cfg> res = q;

    // Pre-fetch variables that will be used several times so as to exploit possible vectorization
    const auto alpha1 = q(Indices::ALPHA1_INDEX);
    const auto m1     = q(Indices::ALPHA1_RHO1_INDEX);
    const auto m1E1   = q(Indices::ALPHA1_RHO1_E1_INDEX);
    const auto m2     = q(Indices::ALPHA2_RHO2_INDEX);
    const auto m2E2   = q(Indices::ALPHA2_RHO2_E2_INDEX);

    // Compute density, velocity (along the dimension) and internal energy of phase 1
    const auto rho1   = m1/alpha1; // TODO: Add treatment for vanishing volume fraction
    const auto inv_m1 = static_cast<Number>(1.0)/m1; // TODO: Add treatment for vanishing volume fraction
    auto e1           = m1E1*inv_m1; // TODO: Add treatment for vanishing volume fraction
    for(std::size_t d = 0; d < Field::dim; ++d) {
      e1 -= static_cast<Number>(0.5)*
            ((q(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1)*
             (q(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1)); // TODO: Add treatment for vanishing volume fraction
    }
    const auto pres1  = (model == TwoFluidModel::HTC_BN) ?
                        EOS_phase1.pres_value_Rhos(rho1, m1E1*inv_m1) : // the slot stores alpha1 rho1 s1
                        EOS_phase1.pres_value_Rhoe(rho1, e1);
    const auto vel1_d = q(Indices::ALPHA1_RHO1_U1_INDEX + curr_d)*inv_m1;
                        // TODO: Add treatment for vanishing volume fraction

    // Compute the flux for the equations "associated" to phase 1
    res(Indices::ALPHA1_INDEX) = static_cast<Number>(0.0);
    res(Indices::ALPHA1_RHO1_INDEX) *= vel1_d;
    for(std::size_t d = 0; d < Field::dim; ++d) {
      res(Indices::ALPHA1_RHO1_U1_INDEX + d) *= vel1_d;
    }
    res(Indices::ALPHA1_RHO1_U1_INDEX + curr_d) += alpha1*pres1;
    res(Indices::ALPHA1_RHO1_E1_INDEX) *= vel1_d;
    res(Indices::ALPHA1_RHO1_E1_INDEX) += alpha1*pres1*vel1_d;

    // Compute density, velocity (along the dimension) and internal energy of phase 2
    const auto alpha2 = static_cast<Number>(1.0) - alpha1;
    const auto rho2   = m2/alpha2; // TODO: Add treatment for vanishing volume fraction
    const auto inv_m2 = static_cast<Number>(1.0)/m2; // TODO: Add treatment for vanishing volume fraction
    auto e2           = m2E2*inv_m2; // TODO: Add treatment for vanishing volume fraction
    for(std::size_t d = 0; d < Field::dim; ++d) {
      e2 -= static_cast<Number>(0.5)*
            ((q(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2)*
             (q(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2)); // TODO: Add treatment for vanishing volume fraction
    }
    const auto pres2  = (model == TwoFluidModel::HTC_BN) ?
                        EOS_phase2.pres_value_Rhos(rho2, m2E2*inv_m2) : // the slot stores alpha2 rho2 s2
                        EOS_phase2.pres_value_Rhoe(rho2, e2);
    const auto vel2_d = q(Indices::ALPHA2_RHO2_U2_INDEX + curr_d)*inv_m2;
                        // TODO: Add treatment for vanishing volume fraction

    // Compute the flux for the equations "associated" to phase 2
    res(Indices::ALPHA2_RHO2_INDEX) *= vel2_d;
    for(std::size_t d = 0; d < Field::dim; ++d) {
      res(Indices::ALPHA2_RHO2_U2_INDEX + d) *= vel2_d;
    }
    res(Indices::ALPHA2_RHO2_U2_INDEX + curr_d) += alpha2*pres2;
    res(Indices::ALPHA2_RHO2_E2_INDEX) *= vel2_d;
    res(Indices::ALPHA2_RHO2_E2_INDEX) += alpha2*pres2*vel2_d;

    // For the HTC-BN model the entropies are transported with the mixture velocity
    if(model == TwoFluidModel::HTC_BN) {
      const auto vel_d = (m1*vel1_d + m2*vel2_d)/(m1 + m2);

      res(Indices::ALPHA1_RHO1_S1_INDEX) = q(Indices::ALPHA1_RHO1_S1_INDEX)*vel_d;
      res(Indices::ALPHA2_RHO2_S2_INDEX) = q(Indices::ALPHA2_RHO2_S2_INDEX)*vel_d;
    }

    return res;
  }

  // Implement functions for second order scheme
  //
  #ifdef ORDER_2
    // Set the primitive variables employed for the reconstruction
    //
    template<class Field>
    inline void Flux<Field>::set_reconstruction_variables(const ReconstructionVariables recon_vars_) {
      recon_vars = recon_vars_;
    }

    // Conversion from conserved to primitive variables
    //
    template<class Field>
    FluxValue<typename Flux<Field>::cfg>
    Flux<Field>::cons2prim(const FluxValue<cfg>& cons) const {
      // Create a suitable variable to set primitive variables
      FluxValue<cfg> prim;

      // Pre-fetch variables that will be used several times so as to exploit possible vectorization
      const auto alpha1 = cons(Indices::ALPHA1_INDEX);
      const auto m1     = cons(Indices::ALPHA1_RHO1_INDEX);
      const auto m1E1   = cons(Indices::ALPHA1_RHO1_E1_INDEX);
      const auto m2     = cons(Indices::ALPHA2_RHO2_INDEX);
      const auto m2E2   = cons(Indices::ALPHA2_RHO2_E2_INDEX);

      // Start with phase 1
      prim(Indices::ALPHA1_INDEX) = alpha1;
      const auto rho1 = m1/alpha1; // TODO: Add treatment for vanishing volume fraction
      prim(Indices::RHO1_INDEX) = rho1;
      const auto inv_m1 = static_cast<Number>(1.0)/m1; // TODO: Add treatment for vanishing volume fraction
      auto e1 = m1E1*inv_m1; // TODO: Add treatment for vanishing volume fraction
      for(std::size_t d = 0; d < Field::dim; ++d) {
        const auto vel1_d = cons(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1;
                            // TODO: Add treatment for vanishing volume fraction

        prim(Indices::U1_INDEX + d) = vel1_d;
        e1 -= static_cast<Number>(0.5)*(vel1_d*vel1_d);
      }
      if(model == TwoFluidModel::HTC_BN) {
        // The slot of the energy stores alpha1 rho1 s1
        prim(Indices::P1_INDEX) = EOS_phase1.pres_value_Rhos(rho1, m1E1*inv_m1);
        if(recon_vars == ReconstructionVariables::Entropy) {
          prim(Indices::S1_INDEX) = m1E1*inv_m1;
        }
      }
      else {
        prim(Indices::P1_INDEX) = EOS_phase1.pres_value_Rhoe(rho1, e1);
        if(recon_vars == ReconstructionVariables::Entropy) {
          prim(Indices::S1_INDEX) = EOS_phase1.s_value_Rhoe(rho1, e1);
        }
      }

      // Proceed with phase 2
      const auto rho2 = m2/(static_cast<Number>(1.0) - alpha1); // TODO: Add treatment for vanishing volume fraction
      prim(Indices::RHO2_INDEX) = rho2;
      const auto inv_m2 = static_cast<Number>(1.0)/m2; // TODO: Add treatment for vanishing volume fraction
      auto e2 = m2E2*inv_m2; // TODO: Add treatment for vanishing volume fraction
      for(std::size_t d = 0; d < Field::dim; ++d) {
        const auto vel2_d = cons(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2;
                            // TODO: Add treatment for vanishing volume fraction

        prim(Indices::U2_INDEX + d) = vel2_d;
        e2 -= static_cast<Number>(0.5)*(vel2_d*vel2_d);
      }
      if(model == TwoFluidModel::HTC_BN) {
        // The slot of the energy stores alpha2 rho2 s2
        prim(Indices::P2_INDEX) = EOS_phase2.pres_value_Rhos(rho2, m2E2*inv_m2);
        if(recon_vars == ReconstructionVariables::Entropy) {
          prim(Indices::S2_INDEX) = m2E2*inv_m2;
        }
      }
      else {
        prim(Indices::P2_INDEX) = EOS_phase2.pres_value_Rhoe(rho2, e2);
        if(recon_vars == ReconstructionVariables::Entropy) {
          prim(Indices::S2_INDEX) = EOS_phase2.s_value_Rhoe(rho2, e2);
        }
      }

      // Return computed primitive variables
      return prim;
    }

    // Conversion from primitive to conserved variables
    //
    template<class Field>
    FluxValue<typename Flux<Field>::cfg> Flux<Field>::prim2cons(const FluxValue<cfg>& prim) const {
      // Create a suitable variable to save the conserved variables
      FluxValue<cfg> cons;

      // Pre-fetch variables that will be used several times so as to exploit possible vectorization
      const auto alpha1 = prim(Indices::ALPHA1_INDEX);
      const auto p1     = prim(Indices::P1_INDEX);
      const auto p2     = prim(Indices::P2_INDEX);
      const auto rho1   = (recon_vars == ReconstructionVariables::Entropy) ?
                          EOS_phase1.rho_value_Ps(p1, prim(Indices::S1_INDEX)) :
                          prim(Indices::RHO1_INDEX);
      const auto rho2   = (recon_vars == ReconstructionVariables::Entropy) ?
                          EOS_phase2.rho_value_Ps(p2, prim(Indices::S2_INDEX)) :
                          prim(Indices::RHO2_INDEX);

      // Start with phase 1
      cons(Indices::ALPHA1_INDEX) = alpha1;
      const auto m1 = alpha1*rho1;
      cons(Indices::ALPHA1_RHO1_INDEX) = m1;
      auto E1 = EOS_phase1.e_value_RhoP(rho1, p1);
      for(std::size_t d = 0; d < Field::dim; ++d) {
        const auto vel1_d = prim(Indices::U1_INDEX + d);

        cons(Indices::ALPHA1_RHO1_U1_INDEX + d) = m1*vel1_d;
        E1 += static_cast<Number>(0.5)*(vel1_d*vel1_d);
      }
      cons(Indices::ALPHA1_RHO1_E1_INDEX) = m1*E1;
      if(model == TwoFluidModel::HTC_BN) {
        const auto s1 = (recon_vars == ReconstructionVariables::Entropy) ?
                        prim(Indices::S1_INDEX) :
                        EOS_phase1.s_value_Rhoe(rho1, EOS_phase1.e_value_RhoP(rho1, p1));
        cons(Indices::ALPHA1_RHO1_S1_INDEX) = m1*s1;
      }

      // Proceed with phase 2
      const auto m2 = (static_cast<Number>(1.0) - alpha1)*rho2;
      cons(Indices::ALPHA2_RHO2_INDEX) = m2;
      auto E2 = EOS_phase2.e_value_RhoP(rho2, p2);
      for(std::size_t d = 0; d < Field::dim; ++d) {
        const auto vel2_d = prim(Indices::U2_INDEX + d);

        cons(Indices::ALPHA2_RHO2_U2_INDEX + d) = m2*vel2_d;
        E2 += static_cast<Number>(0.5)*(vel2_d*vel2_d);
      }
      cons(Indices::ALPHA2_RHO2_E2_INDEX) = m2*E2;
      if(model == TwoFluidModel::HTC_BN) {
        const auto s2 = (recon_vars == ReconstructionVariables::Entropy) ?
                        prim(Indices::S2_INDEX) :
                        EOS_phase2.s_value_Rhoe(rho2, EOS_phase2.e_value_RhoP(rho2, p2));
        cons(Indices::ALPHA2_RHO2_S2_INDEX) = m2*s2;
      }

      // Return computed conserved variables
      return cons;
    }
  #endif

} // end namespace samurai
