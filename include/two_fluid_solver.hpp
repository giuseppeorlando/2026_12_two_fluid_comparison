// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2025
//
#pragma once

#include <samurai/algorithm/update.hpp>
#include <samurai/mr/mesh.hpp>
#include <samurai/bc.hpp>
#include <samurai/box.hpp>
#include <samurai/field.hpp>
#include <samurai/io/hdf5.hpp>

#include <filesystem>
namespace fs = std::filesystem;

// Add header with auxiliary structs
#include "containers.hpp"

// Include the headers with the numerical fluxes
#include "schemes/Rusanov_flux.hpp"
#include "schemes/non_conservative_flux.hpp"
#include "schemes/HTC_flux.hpp"

// Include the test cases
#include "test_case_factory.hpp"

// Define preprocessor to check whether to control data or not
#define VERBOSE

// This is the class for the simulation of the two-fluid model
//
template<std::size_t dim>
class TwoFluidSolver {
public:
  using Config    = samurai::mesh_config<dim>;
  using mesh_type = decltype(samurai::mra::make_empty_mesh(Config()));
  using Field     = samurai::VectorField<mesh_type,
                                         double,
                                         Utilities::EquationData<dim>::NVARS>;
  using Number    = typename samurai::Flux<Field>::Number;  // Define the shortcut for the arithmetic type
  using Indices   = typename samurai::Flux<Field>::Indices; // Shortcut for the indices storage

  TwoFluidSolver(const xt::xtensor_fixed<double, xt::xshape<dim>>& min_corner,
                 const xt::xtensor_fixed<double, xt::xshape<dim>>& max_corner,
                 const Simulation_Parameters<Number>& sim_param,
                 const EOS_Parameters<Number>& eos_param,
                 std::unique_ptr<TestCase<Field>> test_case_); // Class constructor with the arguments related
                                                               // to the grid, to the physics and to the test case

  void run(const std::size_t nfiles = 10); // Function which actually executes the temporal loop

private:
  std::ofstream output_data,
                time_data;   // Auxiliary output file to save relevant fields at final time and saving instants

  // Now we declare some relevant variables
  const samurai::Box<double, dim> box;

  samurai::MRMesh<Config> mesh; // Variable to store the mesh

  using Field_Scalar = samurai::ScalarField<mesh_type, Number>;
  using Field_Vect   = samurai::VectorField<mesh_type, Number, dim>;

  const Number t0; // Initial time of the simulation
  const Number Tf; // Final time of the simulation

  Number cfl; // Courant number of the simulation so as to compute the time step
  Number dt;  // Time-step (in general modified according to CFL)

  const SG_EOS<Number> EOS_phase1; // Equation of state of phase 1
  const SG_EOS<Number> EOS_phase2; // Equation of state of phase 2

  std::unique_ptr<TestCase<Field>> test_case; // Test case (initial and boundary conditions)

  samurai::TwoFluidModel model; // Two-fluid model (for HTC_BN, HTC and AllTopology_HTC the slots of the energies
                                // store the entropies, for HTC and AllTopology_HTC the slots of the momenta
                                // store rho V and w)
  bool entropy_in_slots;        // The slots of the energies store the entropies (HTC_BN, HTC and AllTopology_HTC)
  bool htc_fast_wave;           // The fast wave of the HTC models enters the time step (HTC_BN, HTC_BN_Energy and HTC)

  std::unique_ptr<samurai::Flux<Field>> numerical_flux_cons; // function to compute the numerical flux
                                                             // for the conservative part
                                                             // (this is necessary to call 'make_flux')

  std::unique_ptr<samurai::Flux<Field>> numerical_flux_non_cons; // function to compute the numerical flux
                                                                 // for the non-conservative part
                                                                 // (this is necessary to call 'make_flux')

  fs::path    path;     // Auxiliary variable to store the output directory
  std::string filename; // Auxiliary variable to store the name of output

  Field conserved_variables; // The variable which stores the conserved variables,
                             // namely the variables for which we solve a PDE system

  // Now we declare a bunch of fields which depend from the state, but it is useful
  // to have it for the output
  Field_Scalar rho,
               p,
               rho1,
               p1,
               c1,
               rho2,
               p2,
               c2,
               alpha2,
               Y1,
               Y2,
               T1,
               T2,
               s1,
               s2,
               delta_pres,
               delta_temp;

  Field_Vect vel1,
             vel2,
             vel,
             delta_vel;

  // Now, it's time to declare some member functions that we will employ
  void create_fields(); // Auxiliary routine to initialize the fields to the mesh

  Number get_max_lambda() const; // Compute the estimate of the maximum eigenvalue

  void check_data(); // Auxiliary routine to check if (small) spurious negative values are present

  void update_auxiliary_fields(); // Routine to update auxiliary fields for output and time step update

  void save(const std::string& suffix); // Routine to save the results

  void save_output_data(); // Save the primitive variables in a text file (1D only, gathered on rank 0 with MPI)

  bool is_root() const; // Check if the current process is rank 0 (always true without MPI)

  void print(const std::string& message) const; // Print a message (only from rank 0 with MPI)
};

//////////////////////////////////////////////////////////////
// START WITH THE IMPLEMENTATION OF THE CONSTRUCTOR
//////////////////////////////////////////////////////////////

// Implement class constructor
//
template<std::size_t dim>
TwoFluidSolver<dim>::TwoFluidSolver(const xt::xtensor_fixed<double, xt::xshape<dim>>& min_corner,
                                    const xt::xtensor_fixed<double, xt::xshape<dim>>& max_corner,
                                    const Simulation_Parameters<Number>& sim_param,
                                    const EOS_Parameters<Number>& eos_param,
                                    std::unique_ptr<TestCase<Field>> test_case_):
  box(min_corner, max_corner),
  t0(sim_param.t0), Tf(sim_param.Tf),
  cfl(sim_param.Courant),
  EOS_phase1(eos_param.gamma_1, eos_param.pi_infty_1, eos_param.q_infty_1, eos_param.c_v_1, eos_param.q_prime_1),
  EOS_phase2(eos_param.gamma_2, eos_param.pi_infty_2, eos_param.q_infty_2, eos_param.c_v_2, eos_param.q_prime_2),
  test_case(std::move(test_case_)),
  path(sim_param.save_dir)
  {
    print("Initializing variables\n");

    // Select the two-fluid model
    auto BN_closure = samurai::BNClosure::U1P2;
    if(sim_param.model == "all_topology") {
      model = samurai::TwoFluidModel::AllTopology;
      print("Model: all_topology\n");
    }
    else if(sim_param.model == "bn") {
      model = samurai::TwoFluidModel::BN;
      if(sim_param.closure == "u1p2") {
        BN_closure = samurai::BNClosure::U1P2;
      }
      else if(sim_param.closure == "u2p1") {
        BN_closure = samurai::BNClosure::U2P1;
      }
      else if(sim_param.closure == "all_topology") {
        BN_closure = samurai::BNClosure::AllTopology;
      }
      else {
        throw std::invalid_argument("Unknown closure '" + sim_param.closure + "' "
                                    "(admitted values: u1p2, u2p1, all_topology)");
      }
      print("Model: bn with closure " + sim_param.closure + "\n");
    }
    else if(sim_param.model == "htc_bn") {
      if(dim != 1) {
        throw std::invalid_argument("The model htc_bn is implemented only in 1D (the lift forces are missing)");
      }
      model = sim_param.phase_energies ? samurai::TwoFluidModel::HTC_BN_Energy : samurai::TwoFluidModel::HTC_BN;
      print("Model: htc_bn " + std::string(sim_param.force_f ? "with" : "without") + " force f, " +
            std::string(sim_param.phase_energies ? "phase energies" : "phase entropies") + "\n");
    }
    else if(sim_param.model == "htc") {
      if(dim != 1) {
        throw std::invalid_argument("The model htc is implemented only in 1D (the curl terms are missing)");
      }
      #ifdef ORDER_2
        throw std::invalid_argument("The model htc is implemented only at first order");
      #endif
      model = samurai::TwoFluidModel::HTC;
      print("Model: htc " + std::string(sim_param.abgrall_correction ? "with" : "without") + " Abgrall correction\n");
    }
    else if(sim_param.model == "all_topology_htc") {
      if(dim != 1) {
        throw std::invalid_argument("The model all_topology_htc is implemented only in 1D");
      }
      #ifdef ORDER_2
        throw std::invalid_argument("The model all_topology_htc is implemented only at first order");
      #endif
      model = samurai::TwoFluidModel::AllTopology_HTC;
      print("Model: all_topology_htc " + std::string(sim_param.abgrall_correction ? "with" : "without") +
            " Abgrall correction\n");
    }
    else {
      throw std::invalid_argument("Unknown model '" + sim_param.model + "' "
                                  "(admitted values: all_topology, bn, htc_bn, htc, all_topology_htc)");
    }

    entropy_in_slots = (model == samurai::TwoFluidModel::HTC_BN || samurai::uses_HTC_variables(model));
    htc_fast_wave    = (model == samurai::TwoFluidModel::HTC_BN || model == samurai::TwoFluidModel::HTC_BN_Energy ||
                        model == samurai::TwoFluidModel::HTC);

    // Create empty mesh
    auto config = Config().min_level(sim_param.min_level).max_level(sim_param.max_level).
                           max_stencil_size(samurai::flux_stencil_size).periodic(false);
    mesh = samurai::mra::make_empty_mesh(config);

    // Attach the fields to the mesh
    create_fields();

    // Initialize the fields
    mesh = samurai::mra::make_mesh(box, config);
    conserved_variables.resize();
    rho.resize();
    p.resize();
    rho1.resize();
    p1.resize();
    c1.resize();
    rho2.resize();
    p2.resize();
    c2.resize();
    vel1.resize();
    vel2.resize();
    vel.resize();
    alpha2.resize();
    Y1.resize();
    Y2.resize();
    T1.resize();
    T2.resize();
    s1.resize();
    s2.resize();
    delta_pres.resize();
    delta_temp.resize();
    delta_vel.resize();
    test_case->set_model(model);
    test_case->init_variables(conserved_variables, EOS_phase1, EOS_phase2);
    update_auxiliary_fields();

    // Apply boundary conditions
    test_case->apply_bcs(conserved_variables, EOS_phase1, EOS_phase2);

    // Initialize the numerical fluxes
    if(samurai::uses_HTC_variables(model)) {
      // The scheme of Thomann and Dumbser includes all the terms (the non-conservative flux below is not used)
      numerical_flux_cons = std::make_unique<samurai::HTCFlux<Field>>(EOS_phase1, EOS_phase2, model,
                                                                      sim_param.abgrall_correction);
      numerical_flux_cons->set_flux_name("HTC");
    }
    else {
      numerical_flux_cons = std::make_unique<samurai::RusanovFlux<Field>>(EOS_phase1, EOS_phase2, model);
      numerical_flux_cons->set_flux_name("Rusanov");
    }

    numerical_flux_non_cons = std::make_unique<samurai::NonConservativeFlux<Field>>(EOS_phase1, EOS_phase2,
                                                                                    model, BN_closure,
                                                                                    sim_param.force_f);
    numerical_flux_non_cons->set_flux_name("Non Conservative");

    // Set the variables employed for the reconstruction
    #ifdef ORDER_2
      if(sim_param.reconstruction == "density") {
        numerical_flux_cons->set_reconstruction_variables(samurai::ReconstructionVariables::Density);
      }
      else if(sim_param.reconstruction == "entropy") {
        numerical_flux_cons->set_reconstruction_variables(samurai::ReconstructionVariables::Entropy);
      }
      else {
        throw std::invalid_argument("Unknown reconstruction variables '" + sim_param.reconstruction + "' "
                                    "(admitted values: density, entropy)");
      }
      print("Reconstruction in " + sim_param.reconstruction + "\n");
    #endif
  }

// Auxiliary routine to create the fields
//
template<std::size_t dim>
void TwoFluidSolver<dim>::create_fields() {
  // Create conserved and auxiliary fields
  conserved_variables = samurai::make_vector_field<Number, Field::n_comp>("conserved", mesh);

  rho  = samurai::make_scalar_field<Number>("rho", mesh);
  p    = samurai::make_scalar_field<Number>("p", mesh);

  rho1 = samurai::make_scalar_field<Number>("rho1", mesh);
  p1   = samurai::make_scalar_field<Number>("p1", mesh);
  c1   = samurai::make_scalar_field<Number>("c1", mesh);

  rho2 = samurai::make_scalar_field<Number>("rho2", mesh);
  p2   = samurai::make_scalar_field<Number>("p2", mesh);
  c2   = samurai::make_scalar_field<Number>("c2", mesh);

  vel1 = samurai::make_vector_field<Number, dim>("vel1", mesh);
  vel2 = samurai::make_vector_field<Number, dim>("vel2", mesh);
  vel  = samurai::make_vector_field<Number, dim>("vel", mesh);

  alpha2 = samurai::make_scalar_field<Number>("alpha2", mesh);
  Y1     = samurai::make_scalar_field<Number>("Y1", mesh);
  Y2     = samurai::make_scalar_field<Number>("Y2", mesh);

  T1 = samurai::make_scalar_field<Number>("T1", mesh);
  T2 = samurai::make_scalar_field<Number>("T2", mesh);

  s1 = samurai::make_scalar_field<Number>("s1", mesh);
  s2 = samurai::make_scalar_field<Number>("s2", mesh);

  delta_pres = samurai::make_scalar_field<Number>("delta_pres", mesh);
  delta_temp = samurai::make_scalar_field<Number>("delta_temp", mesh);
  delta_vel  = samurai::make_vector_field<Number, dim>("delta_vel", mesh);
}

//////////////////////////////////////////////////////////////
// FOCUS NOW ON THE AUXILIARY FUNCTIONS
/////////////////////////////////////////////////////////////

// Check if the current process is rank 0 (always true without MPI)
//
template<std::size_t dim>
bool TwoFluidSolver<dim>::is_root() const {
  #ifdef SAMURAI_WITH_MPI
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank == 0;
  #else
    return true;
  #endif
}

// Print a message (only from rank 0 with MPI)
//
template<std::size_t dim>
void TwoFluidSolver<dim>::print(const std::string& message) const {
  if(is_root()) {
    std::cout << message << std::endl;
  }
}

// Compute the estimate of the maximum eigenvalue for CFL condition
//
template<std::size_t dim>
typename TwoFluidSolver<dim>::Number
TwoFluidSolver<dim>::get_max_lambda() const {
  auto local_res = static_cast<Number>(0.0);

  std::array<Number, dim> vel1_loc;
  std::array<Number, dim> vel2_loc;

  samurai::for_each_cell(mesh,
                         [&](const auto& cell)
                            {
                              // Pre-fetch variables used multiple times in order to exploit (possible) vectorization
                              // as well as to enhance readability
                              const auto& local_conserved_variables = conserved_variables[cell];

                              const auto alpha1_loc = local_conserved_variables(Indices::ALPHA1_INDEX);
                              const auto m1_loc     = local_conserved_variables(Indices::ALPHA1_RHO1_INDEX);
                              const auto m1E1_loc   = local_conserved_variables(Indices::ALPHA1_RHO1_E1_INDEX);
                              const auto m2_loc     = local_conserved_variables(Indices::ALPHA2_RHO2_INDEX);
                              const auto m2E2_loc   = local_conserved_variables(Indices::ALPHA2_RHO2_E2_INDEX);

                              // Compute the fluid velocity and the speed of sound of phase 1
                              const auto rho1_loc   = m1_loc/alpha1_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              const auto inv_m1_loc = static_cast<Number>(1.0)/m1_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              auto e1_loc           = m1E1_loc*inv_m1_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              for(std::size_t d = 0; d < dim; ++d) {
                                vel1_loc[d] = local_conserved_variables(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1_loc;
                                              // TODO: Add treatment for vanishing volume fraction
                                e1_loc -= static_cast<Number>(0.5)*(vel1_loc[d]*vel1_loc[d]);
                              }
                              const auto p1_loc = (entropy_in_slots) ?
                                                  EOS_phase1.pres_value_Rhos(rho1_loc, m1E1_loc*inv_m1_loc) :
                                                  EOS_phase1.pres_value_Rhoe(rho1_loc, e1_loc);
                                                  // for HTC_BN, HTC and AllTopology_HTC the slot stores alpha1 rho1 s1
                              const auto c1_loc = EOS_phase1.c_value_RhoP(rho1_loc, p1_loc);

                              // Compute the fluid velocity and the speed of sound of phase 2
                              const auto alpha2_loc = static_cast<Number>(1.0) - alpha1_loc;
                              const auto rho2_loc   = m2_loc/alpha2_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              const auto inv_m2_loc = static_cast<Number>(1.0)/m2_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              auto e2_loc           = m2E2_loc*inv_m2_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              for(std::size_t d = 0; d < dim; ++d) {
                                vel2_loc[d] = local_conserved_variables(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2_loc;
                                              // TODO: Add treatment for vanishing volume fraction
                                e2_loc -= static_cast<Number>(0.5)*(vel2_loc[d]*vel2_loc[d]);
                              }
                              const auto p2_loc = (entropy_in_slots) ?
                                                  EOS_phase2.pres_value_Rhos(rho2_loc, m2E2_loc*inv_m2_loc) :
                                                  EOS_phase2.pres_value_Rhoe(rho2_loc, e2_loc);
                                                  // for HTC_BN, HTC and AllTopology_HTC the slot stores alpha2 rho2 s2
                              const auto c2_loc = EOS_phase2.c_value_RhoP(rho2_loc, p2_loc);

                              // For HTC and AllTopology_HTC the slots of the momenta store rho V and w (1D)
                              const auto Y1_loc = m1_loc/(m1_loc + m2_loc);
                              if(samurai::uses_HTC_variables(model)) {
                                const auto V_loc = local_conserved_variables(Indices::RHO_V_INDEX)/(m1_loc + m2_loc);
                                const auto w_loc = local_conserved_variables(Indices::W_INDEX);
                                vel1_loc[0]      = V_loc + (static_cast<Number>(1.0) - Y1_loc)*w_loc;
                                vel2_loc[0]      = V_loc - Y1_loc*w_loc;
                              }

                              for(std::size_t d = 0; d < dim; ++d) {
                                local_res = std::max(std::max(std::abs(vel1_loc[d]) + c1_loc,
                                                              std::abs(vel2_loc[d]) + c2_loc),
                                                     local_res);
                              }

                              // The fast wave of the HTC models is not bounded by |u_k| + c_k (1D)
                              if(htc_fast_wave) {
                                const auto V_loc  = Y1_loc*vel1_loc[0] + (static_cast<Number>(1.0) - Y1_loc)*vel2_loc[0];
                                const auto s1_loc = (entropy_in_slots) ?
                                                    m1E1_loc*inv_m1_loc : EOS_phase1.s_value_Rhoe(rho1_loc, e1_loc);
                                const auto s2_loc = (entropy_in_slots) ?
                                                    m2E2_loc*inv_m2_loc : EOS_phase2.s_value_Rhoe(rho2_loc, e2_loc);
                                local_res = std::max(std::abs(V_loc) + std::abs(vel1_loc[0] - vel2_loc[0])
                                                     + samurai::HTC_fast_speed(EOS_phase1, EOS_phase2, Y1_loc,
                                                                               rho1_loc, p1_loc, s1_loc,
                                                                               rho2_loc, p2_loc, s2_loc),
                                                     local_res);
                              }
                            }
                        );

  #ifdef SAMURAI_WITH_MPI
    const double local_res_d = static_cast<double>(local_res);
    double global_res;
    MPI_Allreduce(&local_res_d, &global_res, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

    return static_cast<Number>(global_res);
  #else
    return local_res;
  #endif
}

// Auxiliary routine to check if spurious values arise
//
template<std::size_t dim>
void TwoFluidSolver<dim>::check_data() {
  update_auxiliary_fields();

  samurai::for_each_cell(mesh,
                         [&](const auto& cell)
                            {
                              // Pre-fetch local state
                              const auto alpha1_loc = conserved_variables[cell](Indices::ALPHA1_INDEX);
                              const auto m1_loc     = conserved_variables[cell](Indices::ALPHA1_RHO1_INDEX);
                              const auto m2_loc     = conserved_variables[cell](Indices::ALPHA2_RHO2_INDEX);

                              // Check volume fraction, masses and speeds of sound
                              std::string message;
                              if(!std::isfinite(alpha1_loc) ||
                                 alpha1_loc < static_cast<Number>(0.0) || alpha1_loc > static_cast<Number>(1.0)) {
                                message = "Volume fraction of phase 1 = " + std::to_string(alpha1_loc);
                              }
                              else if(!std::isfinite(m1_loc) || m1_loc < static_cast<Number>(0.0)) {
                                message = "Mass of phase 1 = " + std::to_string(m1_loc);
                              }
                              else if(!std::isfinite(m2_loc) || m2_loc < static_cast<Number>(0.0)) {
                                message = "Mass of phase 2 = " + std::to_string(m2_loc);
                              }
                              else if(!std::isfinite(c1[cell])) {
                                message = "Speed of sound of phase 1 = " + std::to_string(c1[cell]);
                              }
                              else if(!std::isfinite(c2[cell])) {
                                message = "Speed of sound of phase 2 = " + std::to_string(c2[cell]);
                              }

                              if(!message.empty()) {
                                std::cerr << message << std::endl;
                                std::cerr << cell << std::endl;
                                save("_diverged");
                                exit(1);
                              }
                            }
                        );
}

// Update auxiliary fields after solution of the system
//
template<std::size_t dim>
void TwoFluidSolver<dim>::update_auxiliary_fields() {
  // Loop over all cells
  samurai::for_each_cell(mesh,
                         [&](const auto& cell)
                            {
                              // Pre-fetch variables used multiple times in order to exploit (possible) vectorization
                              // as well as to enhance readability
                              const auto& local_conserved_variables = conserved_variables[cell];

                              const auto alpha1_loc = local_conserved_variables(Indices::ALPHA1_INDEX);
                              const auto m1_loc     = local_conserved_variables(Indices::ALPHA1_RHO1_INDEX);
                              const auto m1E1_loc   = local_conserved_variables(Indices::ALPHA1_RHO1_E1_INDEX);
                              const auto m2_loc     = local_conserved_variables(Indices::ALPHA2_RHO2_INDEX);
                              const auto m2E2_loc   = local_conserved_variables(Indices::ALPHA2_RHO2_E2_INDEX);

                              // Compute the fields
                              const auto rho_loc     = m1_loc + m2_loc;
                              const auto inv_rho_loc = static_cast<Number>(1.0)/rho_loc;
                              rho[cell]              = rho_loc;

                              const auto rho1_loc   = m1_loc/alpha1_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              rho1[cell]            = rho1_loc;
                              const auto inv_m1_loc = static_cast<Number>(1.0)/m1_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              auto e1_loc           = m1E1_loc*inv_m1_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              for(std::size_t d = 0; d < dim; ++d) {
                                vel1[cell][d] = local_conserved_variables(Indices::ALPHA1_RHO1_U1_INDEX + d)*inv_m1_loc;
                                                // TODO: Add treatment for vanishing volume fraction
                                e1_loc -= static_cast<Number>(0.5)*(vel1[cell][d]*vel1[cell][d]);
                              }
                              const auto p1_loc = (entropy_in_slots) ?
                                                  EOS_phase1.pres_value_Rhos(rho1_loc, m1E1_loc*inv_m1_loc) :
                                                  EOS_phase1.pres_value_Rhoe(rho1_loc, e1_loc);
                                                  // for HTC_BN, HTC and AllTopology_HTC the slot stores alpha1 rho1 s1
                              p1[cell]          = p1_loc;
                              c1[cell]          = EOS_phase1.c_value_RhoP(rho1_loc, p1_loc);
                              const auto T1_loc = EOS_phase1.T_value_RhoP(rho1_loc, p1_loc);
                              T1[cell]          = T1_loc;

                              const auto alpha2_loc = static_cast<Number>(1.0) - alpha1_loc;
                              const auto rho2_loc   = m2_loc/alpha2_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              rho2[cell]            = rho2_loc;
                              const auto inv_m2_loc = static_cast<Number>(1.0)/m2_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              auto e2_loc           = m2E2_loc*inv_m2_loc;
                                                      // TODO: Add treatment for vanishing volume fraction
                              for(std::size_t d = 0; d < dim; ++d) {
                                vel2[cell][d] = local_conserved_variables(Indices::ALPHA2_RHO2_U2_INDEX + d)*inv_m2_loc;
                                                // TODO: Add treatment for vanishing volume fraction
                                e2_loc -= static_cast<Number>(0.5)*(vel2[cell][d]*vel2[cell][d]);
                              }
                              const auto p2_loc = (entropy_in_slots) ?
                                                  EOS_phase2.pres_value_Rhos(rho2_loc, m2E2_loc*inv_m2_loc) :
                                                  EOS_phase2.pres_value_Rhoe(rho2_loc, e2_loc);
                                                  // for HTC_BN, HTC and AllTopology_HTC the slot stores alpha2 rho2 s2
                              p2[cell]          = p2_loc;
                              c2[cell]          = EOS_phase2.c_value_RhoP(rho2_loc, p2_loc);
                              const auto T2_loc = EOS_phase2.T_value_RhoP(rho2_loc, p2_loc);
                              T2[cell]          = T2_loc;

                              // Compute remaining useful fields
                              alpha2[cell] = alpha2_loc;

                              const auto Y1_loc = m1_loc*inv_rho_loc;
                              Y1[cell]          = Y1_loc;
                              const auto Y2_loc = static_cast<Number>(1.0) - Y1_loc;
                              Y2[cell]          = Y2_loc;

                              // For HTC and AllTopology_HTC the slots of the momenta store rho V and w (1D)
                              if(samurai::uses_HTC_variables(model)) {
                                const auto V_loc = local_conserved_variables(Indices::RHO_V_INDEX)*inv_rho_loc;
                                const auto w_loc = local_conserved_variables(Indices::W_INDEX);
                                vel1[cell][0]    = V_loc + Y2_loc*w_loc;
                                vel2[cell][0]    = V_loc - Y1_loc*w_loc;
                              }

                              for(std::size_t d = 0; d < dim; ++d) {
                                vel[cell][d] = Y1_loc*vel1[cell][d]
                                             + Y2_loc*vel2[cell][d];
                              }

                              p[cell] = alpha1_loc*p1_loc
                                      + alpha2_loc*p2_loc;

                              // Save deltas
                              delta_pres[cell] = p1_loc - p2_loc;
                              delta_temp[cell] = T1_loc - T2_loc;
                              for(std::size_t d = 0; d < dim; ++d) {
                                delta_vel[cell][d] = vel1[cell][d] - vel2[cell][d];
                              }

                              // Compute entropies
                              if(entropy_in_slots) {
                                s1[cell] = m1E1_loc*inv_m1_loc;
                                s2[cell] = m2E2_loc*inv_m2_loc;
                              }
                              else {
                                s1[cell] = EOS_phase1.s_value_Rhoe(rho1_loc, e1_loc);
                                s2[cell] = EOS_phase2.s_value_Rhoe(rho2_loc, e2_loc);
                              }
                            }
                        );
}

// Save the conserved and auxiliary fields
//
template<std::size_t dim>
void TwoFluidSolver<dim>::save(const std::string& suffix) {
  if(!fs::exists(path)) {
    fs::create_directories(path);
  }

  samurai::save(path, fmt::format("{}{}", filename, suffix), mesh,
                conserved_variables,
                rho, p, vel,
                vel1, rho1, p1, c1, T1, s1, Y1,
                vel2, rho2, p2, c2, T2, s2, alpha2, Y2,
                delta_pres, delta_temp, delta_vel);
}

// Save the primitive variables in a text file (1D only). With MPI the cells of all the subdomains are gathered on
// rank 0 in rank order, which is the order of the cell centers for the uniform mesh
//
template<std::size_t dim>
void TwoFluidSolver<dim>::save_output_data() {
  static constexpr std::size_t n_cols = 8;

  std::vector<double> data;
  samurai::for_each_cell(mesh,
                         [&](const auto& cell)
                         {
                           data.insert(data.end(),
                                       {static_cast<double>(cell.center()[0]),
                                        static_cast<double>(conserved_variables[cell](Indices::ALPHA1_INDEX)),
                                        static_cast<double>(rho1[cell]),
                                        static_cast<double>(vel1[cell][0]),
                                        static_cast<double>(p1[cell]),
                                        static_cast<double>(rho2[cell]),
                                        static_cast<double>(vel2[cell][0]),
                                        static_cast<double>(p2[cell])});
                         });

  #ifdef SAMURAI_WITH_MPI
    int n_ranks_int;
    MPI_Comm_size(MPI_COMM_WORLD, &n_ranks_int);
    const auto n_ranks    = static_cast<std::size_t>(n_ranks_int);
    const auto local_size = static_cast<int>(data.size());
    std::vector<int> sizes(n_ranks),
                     displs(n_ranks, 0);
    MPI_Gather(&local_size, 1, MPI_INT, sizes.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
    std::vector<double> global_data;
    if(is_root()) {
      for(std::size_t r = 1; r < n_ranks; ++r) {
        displs[r] = displs[r - 1] + sizes[r - 1];
      }
      global_data.resize(static_cast<std::size_t>(displs.back() + sizes.back()));
    }
    MPI_Gatherv(data.data(), local_size, MPI_DOUBLE,
                global_data.data(), sizes.data(), displs.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    data = std::move(global_data);
  #endif

  if(!is_root()) {
    return;
  }
  output_data.open(path.string() + "/output_data.dat", std::ofstream::out);
  output_data << std::setprecision(10);
  for(std::size_t i = 0; i < data.size(); i += n_cols) {
    for(std::size_t j = 0; j < n_cols; ++j) {
      output_data << std::setw(20) << std::left << data[i + j];
    }
    output_data << std::endl;
  }
  output_data.close();
}

//////////////////////////////////////////////////////////////
// IMPLEMENT THE FUNCTION THAT EFFECTIVELY SOLVES THE PROBLEM
/////////////////////////////////////////////////////////////

// Implement the function that effectively performs the temporal loop
//
template<std::size_t dim>
void TwoFluidSolver<dim>::run(const std::size_t nfiles) {
  // Default output arguments
  #ifdef ORDER_2
    filename = "Rusanov_Flux_order2";
  #else
    filename = "Rusanov_Flux_order1";
  #endif

  const auto dt_save = Tf/static_cast<Number>(nfiles);

  // Auxiliary variables to save updated fields
  auto conserved_variables_np1 = samurai::make_vector_field<Number, Field::n_comp>("conserved_np1", mesh);
  #ifdef ORDER_2
    auto conserved_variables_old = samurai::make_vector_field<Number, Field::n_comp>("conserved_old", mesh);
  #endif

  // Create the flux variables
  auto Rusanov_flux         = numerical_flux_cons->make_flux();
  auto NonConservative_flux = numerical_flux_non_cons->make_flux();

  // Forward Euler step for the hyperbolic operator (one stage of the SSP-RK2 scheme with ORDER_2)
  auto hyperbolic_step = [&]()
                         {
                           try {
                             if(samurai::uses_HTC_variables(model)) {
                               conserved_variables_np1 = conserved_variables
                                                       - dt*Rusanov_flux(conserved_variables); // HTC flux
                             }
                             else {
                               conserved_variables_np1 = conserved_variables
                                                       - dt*Rusanov_flux(conserved_variables)
                                                       - dt*NonConservative_flux(conserved_variables);
                             }
                           }
                           catch(const std::exception& e) {
                             std::cerr << e.what() << std::endl;
                             update_auxiliary_fields();
                             save("_diverged");
                             exit(1);
                           }
                           samurai::swap(conserved_variables, conserved_variables_np1);
                           #ifdef VERBOSE
                             check_data();
                           #endif
                         };

  // Save the initial condition
  const std::string suffix_init = (nfiles != 1) ? "_ite_" + Utilities::unsigned_to_string(0) : "";
  save(suffix_init);
  if(is_root()) {
    time_data.open(path.string() + "/time_save.dat", std::ofstream::out);
    time_data << static_cast<Number>(t0) << std::endl;
    time_data.close();
  }

  // Set mesh size
  const auto dx = static_cast<Number>(mesh.cell_length(mesh.max_level()));
  using mesh_id_t = typename mesh_type::mesh_id_t;
  auto n_elements = static_cast<unsigned>(mesh[mesh_id_t::cells].nb_cells());
  #ifdef SAMURAI_WITH_MPI
    const auto n_elements_per_subdomain = n_elements;
    MPI_Allreduce(&n_elements_per_subdomain, &n_elements, 1, MPI_UNSIGNED, MPI_SUM, MPI_COMM_WORLD);
  #endif
  print("Number of initial elements = " + std::to_string(n_elements) + "\n");

  // Start the loop
  std::size_t nsave = 0;
  std::size_t nt    = 0;
  auto t            = static_cast<Number>(t0);
  while(t != Tf) {
    // Compute time step
    dt = std::min(Tf - t, cfl*dx/get_max_lambda());
    t += dt;
    print(fmt::format("Iteration {}: t = {}, dt = {}", ++nt, t, dt));

    // Apply the numerical scheme
    #ifdef ORDER_2
      // SSP-RK2: two forward Euler steps and average with the initial state
      conserved_variables_old = conserved_variables;
      hyperbolic_step();
      hyperbolic_step();
      conserved_variables_np1 = static_cast<Number>(0.5)*
                                (conserved_variables_old + conserved_variables);
      samurai::swap(conserved_variables, conserved_variables_np1);
    #else
      hyperbolic_step();
    #endif

    // Save the results
    if(t >= static_cast<Number>(nsave + 1)*dt_save || t == Tf) {
      update_auxiliary_fields();

      const std::string suffix = (nfiles != 1) ? "_ite_" + Utilities::unsigned_to_string(++nsave) : "";
      save(suffix);

      // Save the instant of the saving (only from rank 0 with MPI)
      if(is_root()) {
        time_data.open(path.string() + "/time_save.dat", std::ios_base::app);
        time_data << t << std::endl;
        time_data.close();
      }

      // Save the primitive variables in a text file (1D only)
      if constexpr(dim == 1) {
        save_output_data();
      }
    }
  }
}
