// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2026
//
#pragma once

#include <fstream>

#include <nlohmann/json.hpp>

#include "test_case.hpp"
#include "default_bc.hpp"

/**
 * Test case: 1D Riemann problem.
 * The left state is imposed for x <= xd, the right state otherwise. Each state is given
 * in terms of the primitive variables (alpha1, rho1, u1, p1, rho2, u2, p2).
 * Boundary conditions, selected through the key "bc": "neumann" imposes homogeneous Neumann conditions (ghost
 * cells equal to the interior cells, so that the waves leave the domain), "dirichlet" imposes the left and right
 * states in the ghost cells (Default boundary condition).
 *
 * Parameter file (json), with the default values in brackets:
 *   "xd" [0.7]: location of the initial discontinuity
 *   "alpha1L" [0.8], "rho1L" [1.0], "u1L" [-10.0], "p1L" [1000.0],
 *   "rho2L" [1.0], "u2L" [-26.0], "p2L" [1000.0]: left state
 *   "alpha1R" [0.3], "rho1R" [1.0], "u1R" [-10.0], "p1R" [0.1],
 *   "rho2R" [1.0], "u2R" [-26.0], "p2R" [0.1]: right state
 *   "bc" ["neumann"]: boundary conditions ("neumann" or "dirichlet")
 */
template<class Field>
class Riemann1D final: public TestCase<Field> {
public:
  using Number  = typename TestCase<Field>::Number;
  using Indices = Utilities::EquationData<Field::dim>;
  using State   = xt::xtensor_fixed<Number, xt::xshape<Field::n_comp>>;

  explicit Riemann1D(const std::string& param_file); // Constructor which reads the parameter file

  void init_variables(Field& conserved_variables,
                      const EOS<Number>& EOS_phase1,
                      const EOS<Number>& EOS_phase2) const override; // Initialize the conserved variables

  void apply_bcs(Field& conserved_variables,
                 const EOS<Number>& EOS_phase1,
                 const EOS<Number>& EOS_phase2) const override; // Attach the boundary conditions

private:
  // Primitive state of the Riemann problem
  struct PrimitiveState {
    Number alpha1;
    Number rho1;
    Number u1;
    Number p1;
    Number rho2;
    Number u2;
    Number p2;
  };

  Number xd; // Location of the initial discontinuity

  PrimitiveState left_state;  // Left state
  PrimitiveState right_state; // Right state

  bool neumann_bc; // Homogeneous Neumann boundary conditions (otherwise the left and right states are imposed)

  State prim2cons(const PrimitiveState& prim,
                  const EOS<Number>& EOS_phase1,
                  const EOS<Number>& EOS_phase2) const; // Conserved variables of a primitive state
};

// Constructor which reads the parameter file
//
template<class Field>
Riemann1D<Field>::Riemann1D(const std::string& param_file) {
  std::ifstream ifs(param_file);
  if(!ifs) {
    throw std::runtime_error("Riemann1D: cannot open the parameter file '" + param_file + "'");
  }
  const auto input = nlohmann::json::parse(ifs, nullptr, true, true); // comments (// and /* */) are allowed

  xd = input.value("xd", static_cast<Number>(0.7));

  left_state.alpha1 = input.value("alpha1L", static_cast<Number>(0.8));
  left_state.rho1   = input.value("rho1L", static_cast<Number>(1.0));
  left_state.u1     = input.value("u1L", static_cast<Number>(-10.0));
  left_state.p1     = input.value("p1L", static_cast<Number>(1000.0));
  left_state.rho2   = input.value("rho2L", static_cast<Number>(1.0));
  left_state.u2     = input.value("u2L", static_cast<Number>(-26.0));
  left_state.p2     = input.value("p2L", static_cast<Number>(1000.0));

  right_state.alpha1 = input.value("alpha1R", static_cast<Number>(0.3));
  right_state.rho1   = input.value("rho1R", static_cast<Number>(1.0));
  right_state.u1     = input.value("u1R", static_cast<Number>(-10.0));
  right_state.p1     = input.value("p1R", static_cast<Number>(0.1));
  right_state.rho2   = input.value("rho2R", static_cast<Number>(1.0));
  right_state.u2     = input.value("u2R", static_cast<Number>(-26.0));
  right_state.p2     = input.value("p2R", static_cast<Number>(0.1));

  const std::string bc = input.value("bc", "neumann");
  if(bc != "dirichlet" && bc != "neumann") {
    throw std::invalid_argument("Riemann1D: unknown boundary condition '" + bc + "' "
                                "(admitted values: neumann, dirichlet)");
  }
  neumann_bc = (bc == "neumann");
}

// Conserved variables of a primitive state
//
template<class Field>
typename Riemann1D<Field>::State
Riemann1D<Field>::prim2cons(const PrimitiveState& prim,
                            const EOS<Number>& EOS_phase1,
                            const EOS<Number>& EOS_phase2) const {
  State q;

  q(Indices::ALPHA1_INDEX) = prim.alpha1;

  const auto m1 = prim.alpha1*prim.rho1;
  q(Indices::ALPHA1_RHO1_INDEX)    = m1;
  q(Indices::ALPHA1_RHO1_U1_INDEX) = m1*prim.u1;
  q(Indices::ALPHA1_RHO1_E1_INDEX) = m1*(EOS_phase1.e_value_RhoP(prim.rho1, prim.p1) +
                                         static_cast<Number>(0.5)*prim.u1*prim.u1);
  if(this->model == samurai::TwoFluidModel::HTC_BN || samurai::uses_HTC_variables(this->model)) {
    q(Indices::ALPHA1_RHO1_S1_INDEX) = m1*EOS_phase1.s_value_Rhoe(prim.rho1,
                                                                  EOS_phase1.e_value_RhoP(prim.rho1, prim.p1));
  }

  const auto m2 = (static_cast<Number>(1.0) - prim.alpha1)*prim.rho2;
  q(Indices::ALPHA2_RHO2_INDEX)    = m2;
  q(Indices::ALPHA2_RHO2_U2_INDEX) = m2*prim.u2;
  q(Indices::ALPHA2_RHO2_E2_INDEX) = m2*(EOS_phase2.e_value_RhoP(prim.rho2, prim.p2) +
                                         static_cast<Number>(0.5)*prim.u2*prim.u2);
  if(this->model == samurai::TwoFluidModel::HTC_BN || samurai::uses_HTC_variables(this->model)) {
    q(Indices::ALPHA2_RHO2_S2_INDEX) = m2*EOS_phase2.s_value_Rhoe(prim.rho2,
                                                                  EOS_phase2.e_value_RhoP(prim.rho2, prim.p2));
  }

  // For HTC and AllTopology_HTC the slots of the momenta store the mixture momentum and the relative velocity (1D)
  if(samurai::uses_HTC_variables(this->model)) {
    q(Indices::RHO_V_INDEX) = m1*prim.u1 + m2*prim.u2;
    q(Indices::W_INDEX)     = prim.u1 - prim.u2;
  }

  return q;
}

// Initialize the conserved variables
//
template<class Field>
void Riemann1D<Field>::init_variables(Field& conserved_variables,
                                      const EOS<Number>& EOS_phase1,
                                      const EOS<Number>& EOS_phase2) const {
  const auto qL = prim2cons(left_state, EOS_phase1, EOS_phase2);
  const auto qR = prim2cons(right_state, EOS_phase1, EOS_phase2);

  samurai::for_each_cell(conserved_variables.mesh(),
                         [&](const auto& cell)
                            {
                              const auto x = static_cast<Number>(cell.center()[0]);

                              conserved_variables[cell] = (x <= xd) ? qL : qR;
                            }
                        );
}

// Attach the boundary conditions
//
template<class Field>
void Riemann1D<Field>::apply_bcs(Field& conserved_variables,
                                 const EOS<Number>& EOS_phase1,
                                 const EOS<Number>& EOS_phase2) const {
  if(neumann_bc) {
    samurai::make_bc<samurai::Neumann<1>>(conserved_variables); // homogeneous Neumann on all the boundaries
    return;
  }

  const auto qL = prim2cons(left_state, EOS_phase1, EOS_phase2);
  const auto qR = prim2cons(right_state, EOS_phase1, EOS_phase2);

  const samurai::DirectionVector<Field::dim> left  = {-1};
  const samurai::DirectionVector<Field::dim> right = {1};

  samurai::make_bc<Default>(conserved_variables,
                            [qL](const auto& /*normal*/, const auto& /*cell_in*/, const auto& /*coord*/)
                            {
                              return qL;
                            })->on(left);
  samurai::make_bc<Default>(conserved_variables,
                            [qR](const auto& /*normal*/, const auto& /*cell_in*/, const auto& /*coord*/)
                            {
                              return qR;
                            })->on(right);
}
