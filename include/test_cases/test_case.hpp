// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2026
//
#pragma once

#include "eos.hpp"
#include "flux_base.hpp"

/**
 * Abstract base class for all the test cases. The solver only knows this interface:
 * - init_variables sets the conserved variables on the mesh already created by the solver
 *   (the auxiliary fields are then computed by the solver from the conserved variables);
 * - apply_bcs attaches the boundary conditions to the conserved variables.
 * The two-fluid model is set by the solver before the initialization, since for the HTC model
 * the slots of the momenta and of the energies store other variables.
 * The parameters of each test case are read by its constructor from a dedicated json file.
 */
template<class Field>
class TestCase {
public:
  using Number = typename Field::value_type; // Shortcut for the arithmetic type

  virtual ~TestCase() = default; // Virtual destructor (we work through the base class)

  virtual void init_variables(Field& conserved_variables,
                              const EOS<Number>& EOS_phase1,
                              const EOS<Number>& EOS_phase2) const = 0; // Initialize the conserved variables

  virtual void apply_bcs(Field& conserved_variables,
                         const EOS<Number>& EOS_phase1,
                         const EOS<Number>& EOS_phase2) const = 0; // Attach the boundary conditions

  void set_model(const samurai::TwoFluidModel model_) {
    model = model_;
  } // Set the two-fluid model

protected:
  samurai::TwoFluidModel model = samurai::TwoFluidModel::AllTopology; // Two-fluid model
};
