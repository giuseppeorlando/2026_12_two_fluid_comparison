// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2025
//
#pragma once

namespace Utilities {

  // Auxiliary function to convert unsigned to string
  //
  template<typename T>
  std::string unsigned_to_string(const T value, const unsigned digits = 5) {
    std::string lc_string = std::to_string(value);

    if(lc_string.size() < digits) {
      // We have to add the padding zeroes in front of the number
      const unsigned int padding_position = (lc_string[0] == '-') ? 1 : 0;

      const std::string padding(digits - lc_string.size(), '0');
      lc_string.insert(padding_position, padding);
    }

    return lc_string;
  }

  // Auxiliary struct to memorize indices
  //
  template<std::size_t dim>
  struct EquationData {
    // Declare suitable static variables for the sake of generalities in the indices
    static constexpr std::size_t ALPHA1_INDEX         = 0;
    static constexpr std::size_t ALPHA1_RHO1_INDEX    = 1;
    static constexpr std::size_t ALPHA1_RHO1_U1_INDEX = 2;
    static constexpr std::size_t ALPHA1_RHO1_E1_INDEX = ALPHA1_RHO1_U1_INDEX + dim;
    static constexpr std::size_t ALPHA2_RHO2_INDEX    = ALPHA1_RHO1_E1_INDEX + 1;
    static constexpr std::size_t ALPHA2_RHO2_U2_INDEX = ALPHA2_RHO2_INDEX + 1;
    static constexpr std::size_t ALPHA2_RHO2_E2_INDEX = ALPHA2_RHO2_U2_INDEX + dim;

    // For the HTC-BN model the slots of the energies store the entropies alpha1 rho1 s1 and alpha2 rho2 s2
    static constexpr std::size_t ALPHA1_RHO1_S1_INDEX = ALPHA1_RHO1_E1_INDEX;
    static constexpr std::size_t ALPHA2_RHO2_S2_INDEX = ALPHA2_RHO2_E2_INDEX;

    // For the HTC model (1D) the slots of the phase momenta store the mixture momentum rho V
    // and the relative velocity w = u1 - u2 (the slots of the energies store the entropies as for HTC-BN)
    static constexpr std::size_t RHO_V_INDEX = ALPHA1_RHO1_U1_INDEX;
    static constexpr std::size_t W_INDEX     = ALPHA2_RHO2_U2_INDEX;

    // Indices of the primitive variables (the density slots store the specific entropies
    // when the reconstruction is performed in entropy)
    static constexpr std::size_t RHO1_INDEX = ALPHA1_RHO1_INDEX;
    static constexpr std::size_t S1_INDEX   = RHO1_INDEX;
    static constexpr std::size_t U1_INDEX   = ALPHA1_RHO1_U1_INDEX;
    static constexpr std::size_t P1_INDEX   = ALPHA1_RHO1_E1_INDEX;
    static constexpr std::size_t RHO2_INDEX = ALPHA2_RHO2_INDEX;
    static constexpr std::size_t S2_INDEX   = RHO2_INDEX;
    static constexpr std::size_t U2_INDEX   = ALPHA2_RHO2_U2_INDEX;
    static constexpr std::size_t P2_INDEX   = ALPHA2_RHO2_E2_INDEX;

    static constexpr std::size_t NVARS = ALPHA2_RHO2_E2_INDEX + 1;
  };

  // Reconstruction for second order scheme
  //
  template<class Field, typename cfg>
  void perform_reconstruction(const samurai::FluxValue<cfg>& primLL,
                              const samurai::FluxValue<cfg>& primL,
                              const samurai::FluxValue<cfg>& primR,
                              const samurai::FluxValue<cfg>& primRR,
                              samurai::FluxValue<cfg>& primL_recon,
                              samurai::FluxValue<cfg>& primR_recon) {
    using Number = typename Field::value_type; // Define the shortcut for the arithmetic type

    // Initialize with the original state
    primL_recon = primL;
    primR_recon = primR;

    // Perform the reconstruction
    const auto beta = static_cast<Number>(1.0); // MINMOD limiter
    for(std::size_t comp = 0; comp < Field::n_comp; ++comp) {
      if(primR(comp) - primL(comp) > static_cast<Number>(0.0)) {
        primL_recon(comp) += static_cast<Number>(0.5)*
                             std::max(static_cast<Number>(0.0),
                                      std::max(std::min(beta*(primL(comp) - primLL(comp)),
                                                        primR(comp) - primL(comp)),
                                               std::min(primL(comp) - primLL(comp),
                                                        beta*(primR(comp) - primL(comp)))));
      }
      else if(primR(comp) - primL(comp) < static_cast<Number>(0.0)) {
        primL_recon(comp) += static_cast<Number>(0.5)*
                             std::min(static_cast<Number>(0.0),
                                      std::min(std::max(beta*(primL(comp) - primLL(comp)),
                                                        primR(comp) - primL(comp)),
                                               std::max(primL(comp) - primLL(comp),
                                                        beta*(primR(comp) - primL(comp)))));
      }

      if(primRR(comp) - primR(comp) > static_cast<Number>(0.0)) {
        primR_recon(comp) -= static_cast<Number>(0.5)*
                             std::max(static_cast<Number>(0.0),
                                      std::max(std::min(beta*(primR(comp) - primL(comp)),
                                                        primRR(comp) - primR(comp)),
                                               std::min(primR(comp) - primL(comp),
                                                        beta*(primRR(comp) - primR(comp)))));
      }
      else if(primRR(comp) - primR(comp) < static_cast<Number>(0.0)) {
        primR_recon(comp) -= static_cast<Number>(0.5)*
                             std::min(static_cast<Number>(0.0),
                                      std::min(std::max(beta*(primR(comp) - primL(comp)),
                                                        primRR(comp) - primR(comp)),
                                               std::max(primR(comp) - primL(comp),
                                                        beta*(primRR(comp) - primR(comp)))));
      }
    }
  }

} // end of namespace
