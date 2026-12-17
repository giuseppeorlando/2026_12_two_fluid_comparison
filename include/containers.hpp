// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2025
//
#pragma once

#include <string>

// Declare a struct with the simulation parameters
//
template<typename T = double>
struct Simulation_Parameters {
  // Physical parameters
  double xL;
  double xR;
  double yL;
  double yR;

  T t0;
  T Tf;

  // Model parameters
  std::string model;              // Two-fluid model ("all_topology", "bn", "htc_bn", "htc" or "all_topology_htc")
  std::string closure;            // Closure of the Baer-Nunziato model ("u1p2", "u2p1" or "all_topology", only for bn)
  bool        force_f;            // Include the force f = rho Y1 Y2 (s1 grad(T1) - s2 grad(T2)) (only for "htc_bn")
  bool        phase_energies;     // Use the phase total energies instead of the phase entropies (only for "htc_bn")
  bool        abgrall_correction; // Apply the Abgrall correction (only for "htc" and "all_topology_htc")

  // Numerical parameters
  T Courant;

  std::string reconstruction; // Primitive variables employed for the reconstruction
                              // ("density" or "entropy", only for ORDER_2)

  // Mesh parameters
  std::size_t min_level;
  std::size_t max_level;

  // Output parameters
  std::string save_dir;
  std::size_t nfiles;

  // Test case
  std::string test_case;       // Name of the test case
  std::string test_case_param; // Parameter file of the test case
};

// Declare a struct with EOS parameters
//
template<typename T = double>
struct EOS_Parameters {
  // SG-EOS parameters phase 1
  T gamma_1;
  T pi_infty_1;
  T q_infty_1;
  T c_v_1;
  T q_prime_1;

  // SG-EOS parameters phase 2
  T gamma_2;
  T pi_infty_2;
  T q_infty_2;
  T c_v_2;
  T q_prime_2;
};
