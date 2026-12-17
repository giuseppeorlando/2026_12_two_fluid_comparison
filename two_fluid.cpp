// Copyright 2021 SAMURAI TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.
//
// Author: Giuseppe Orlando, 2025
//
#include <CLI/CLI.hpp>

#include <nlohmann/json.hpp>

#include "two_fluid_solver.hpp"

static constexpr std::size_t dim = 1; // Spatial dimension (fixed at compile time)

// Main function to run the program
//
int main(int argc, char* argv[]) {
  using json = nlohmann::json;

  auto& app = samurai::initialize("Rusanov flux with non-conservative terms for the two-fluid model", argc, argv);

  // Read the JSON input file, given as first argument (default: input_riemann_1d.json).
  // It has to be read before parsing the command line, since its values are the defaults of the options
  std::string input_file = "input_riemann_1d.json";
  if(argc > 1 && argv[1][0] != '-') {
    input_file = argv[1];
  }
  app.add_option("input_file", input_file, "JSON input file (first argument)")->capture_default_str();

  std::ifstream ifs(input_file);
  if(!ifs) {
    std::cerr << "Cannot open the input file '" << input_file << "'" << std::endl;
    return 1;
  }
  json input = json::parse(ifs, nullptr, true, true); // comments (// and /* */) are allowed

  // Set and declare simulation parameters
  using Number = TwoFluidSolver<dim>::Number;
  Simulation_Parameters<Number> sim_param;

  // Physical parameters
  sim_param.xL = input.value("xL", static_cast<double>(0.0));
  sim_param.xR = input.value("xR", static_cast<double>(1.0));
  sim_param.yL = input.value("yL", static_cast<double>(0.0));
  sim_param.yR = input.value("yR", static_cast<double>(1.0));

  sim_param.t0 = input.value("t0", static_cast<Number>(0.0));
  sim_param.Tf = input.value("Tf", static_cast<Number>(0.007));

  // Model parameters
  sim_param.model              = input.value("model", "all_topology");
  sim_param.closure            = input.value("closure", "u1p2");
  sim_param.force_f            = input.value("force_f", true);
  sim_param.phase_energies     = input.value("phase_energies", true);
  sim_param.abgrall_correction = input.value("abgrall_correction", true);

  // Numerical parameters
  sim_param.Courant        = input.value("cfl", static_cast<Number>(0.2));
  sim_param.reconstruction = input.value("reconstruction", "density");

  // Mesh parameters
  sim_param.min_level = input.value("min-level", static_cast<std::size_t>(10));
  sim_param.max_level = input.value("max-level", static_cast<std::size_t>(10));

  // Output parameters
  sim_param.save_dir = input.value("save-dir", "RESULTS");
  sim_param.nfiles   = input.value("nfiles", static_cast<std::size_t>(10));

  // Test case
  sim_param.test_case       = input.value("test_case", "riemann_1d");
  sim_param.test_case_param = input.value("test_case_param", "include/test_cases/cases/riemann_1d/chs_2017.json");

  // Allow for parsing from command line
  // Physical parameters
  app.add_option("--xL", sim_param.xL, "x Left-end of the domain")->capture_default_str()->group("Physical parameters");
  app.add_option("--xR", sim_param.xR, "x Right-end of the domain")->capture_default_str()->group("Physical parameters");
  app.add_option("--yL", sim_param.yL, "y Bottom-end of the domain")->capture_default_str()->group("Physical parameters");
  app.add_option("--yR", sim_param.yR, "y Top-end of the domain")->capture_default_str()->group("Physical parameters");

  app.add_option("--t0", sim_param.t0, "Initial time")->capture_default_str()->group("Physical parameters");
  app.add_option("--Tf", sim_param.Tf, "Final time")->capture_default_str()->group("Physical parameters");

  // Model parameters
  app.add_option("--model", sim_param.model, "Two-fluid model (all_topology, bn, htc_bn, htc or all_topology_htc)")
                 ->capture_default_str()->group("Model parameters");
  app.add_option("--closure", sim_param.closure,
                 "Closure of the Baer-Nunziato model (u1p2, u2p1 or all_topology, only for bn)")
                 ->capture_default_str()->group("Model parameters");
  app.add_option("--force_f", sim_param.force_f,
                 "Include the force f = rho Y1 Y2 (s1 grad(T1) - s2 grad(T2)) (only for htc_bn)")
                 ->capture_default_str()->group("Model parameters");
  app.add_option("--phase_energies", sim_param.phase_energies,
                 "Use the phase total energies instead of the phase entropies (only for htc_bn)")
                 ->capture_default_str()->group("Model parameters");
  app.add_option("--abgrall_correction", sim_param.abgrall_correction,
                 "Apply the Abgrall correction (only for htc and all_topology_htc)")
                 ->capture_default_str()->group("Model parameters");

  // Numerical parameters
  app.add_option("--cfl", sim_param.Courant, "The Courant number")->capture_default_str()->group("Numerical parameters");
  app.add_option("--reconstruction", sim_param.reconstruction,
                 "Variables for the reconstruction (density or entropy, only with ORDER_2)")
                 ->capture_default_str()->group("Numerical parameters");

  // Output parameters
  app.add_option("--save-dir", sim_param.save_dir, "Output directory")->capture_default_str()->group("Output parameters");
  app.add_option("--nfiles", sim_param.nfiles, "Number of output files")->capture_default_str()->group("Output parameters");

  // Test case
  app.add_option("--test_case", sim_param.test_case, "Test case")->capture_default_str()->group("Test case");
  app.add_option("--test_case_param", sim_param.test_case_param,
                 "Parameter file of the test case")->capture_default_str()->group("Test case");

  // Set and declare simulation parameters related to EOS
  EOS_Parameters<Number> eos_param;

  eos_param.gamma_1    = input.value("gamma_1", static_cast<Number>(3.0));
  eos_param.pi_infty_1 = input.value("pi_infty_1", static_cast<Number>(1e2));
  eos_param.q_infty_1  = input.value("q_infty_1", static_cast<Number>(0.0));
  eos_param.c_v_1      = input.value("c_v_1", static_cast<Number>(1.040e3));
  eos_param.q_prime_1  = input.value("q_prime_1", static_cast<Number>(0.0));

  eos_param.gamma_2    = input.value("gamma_2", static_cast<Number>(1.4));
  eos_param.pi_infty_2 = input.value("pi_infty_2", static_cast<Number>(0.0));
  eos_param.q_infty_2  = input.value("q_infty_2", static_cast<Number>(0.0));
  eos_param.c_v_2      = input.value("c_v_2", static_cast<Number>(1.040e3));
  eos_param.q_prime_2  = input.value("q_prime_2", static_cast<Number>(0.0));

  // Allow for parsing from command line
  app.add_option("--gamma_1", eos_param.gamma_1, "gamma_1")->capture_default_str()->group("EOS parameters");
  app.add_option("--pi_infty_1", eos_param.pi_infty_1, "pi_infty_1")->capture_default_str()->group("EOS parameters");
  app.add_option("--q_infty_1", eos_param.q_infty_1, "q_infty_1")->capture_default_str()->group("EOS parameters");
  app.add_option("--c_v_1", eos_param.c_v_1, "c_v_1")->capture_default_str()->group("EOS parameters");
  app.add_option("--q_prime_1", eos_param.q_prime_1, "q_prime_1")->capture_default_str()->group("EOS parameters");

  app.add_option("--gamma_2", eos_param.gamma_2, "gamma_2")->capture_default_str()->group("EOS parameters");
  app.add_option("--pi_infty_2", eos_param.pi_infty_2, "pi_infty_2")->capture_default_str()->group("EOS parameters");
  app.add_option("--q_infty_2", eos_param.q_infty_2, "q_infty_2")->capture_default_str()->group("EOS parameters");
  app.add_option("--c_v_2", eos_param.c_v_2, "c_v_2")->capture_default_str()->group("EOS parameters");
  app.add_option("--q_prime_2", eos_param.q_prime_2, "q_prime_2")->capture_default_str()->group("EOS parameters");

  CLI11_PARSE(app, argc, argv);

  if(sim_param.min_level != sim_param.max_level) {
    std::cerr << "min-level different than max-level: "
              << "multi-resolution not supported in current implementation. Check input file."
              << std::endl;
    return 1;
  }

  // Create the test case (after parsing, so that the command-line options are taken into account)
  using Field = TwoFluidSolver<dim>::Field;
  auto test_case = make_test_case<Field>(sim_param.test_case, sim_param.test_case_param);

  // Create the instance of the class to perform the simulation
  xt::xtensor_fixed<double, xt::xshape<dim>> min_corner;
  xt::xtensor_fixed<double, xt::xshape<dim>> max_corner;
  static_assert(dim == 1 || dim == 2, "Only 1D and 2D simulations are supported");
  if constexpr(dim == 1) {
    min_corner = {sim_param.xL};
    max_corner = {sim_param.xR};
  }
  else {
    min_corner = {sim_param.xL, sim_param.yL};
    max_corner = {sim_param.xR, sim_param.yR};
  }
  auto TwoFluidSolver_Sim = TwoFluidSolver<dim>(min_corner, max_corner,
                                                sim_param, eos_param, std::move(test_case));

  TwoFluidSolver_Sim.run(sim_param.nfiles);

  samurai::finalize();

  return 0;
}
