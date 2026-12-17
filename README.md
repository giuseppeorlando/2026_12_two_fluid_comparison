This repository contains numerical solvers for the comparison of multi-fluid models for two-phase flows.
It originates from the solver for the all-topology two-fluid model presented in ``An all-topology two-fluid model for two-phase flows derived through Hamilton's Stationary Action Principle'', published in Proceedings of the Royal Society A 482(2334): 20250835 (2026), https://doi.org/10.1098/rspa.2025.0835 (preprint available at https://hal.science/hal-05249139), whose original implementation is available at https://github.com/hpc-maths/2025_09_two_fluid_all_topology.
The implementation is carried out in the framework of [samurai](https://github.com/hpc-maths/samurai).

In order to build the executable, please first install ```samurai``` following the instructions at https://github.com/hpc-maths/samurai. Please, include ```nlohmann```in your ```conda```environment

```bash
conda install nlohmann_json
```

We provide a conda environment file (```conda/environment_samurai.yml```) to facilitate the setup process. You can create and activate the conda environment by running the following commands in your terminal:

```bash
conda env create -f conda/environment_samurai.yml
conda activate samurai-0.33
```

To build the executable, run

```bash
./configure.sh
```

The second order scheme (MUSCL reconstruction and SSP-RK2 time integration) is enabled by uncommenting `#define ORDER_2` in `include/schemes/flux_base.hpp`.
The primitive variables employed for the reconstruction are selected through the key `reconstruction` of the input file: `density` (alpha1, rho1, u1, p1, rho2, u2, p2) or `entropy` (alpha1, s1, u1, p1, s2, u2, p2), as in Crouzet et al., ESAIM: Proceedings 40 (2013).
The spatial dimension is fixed at compile time in `two_fluid.cpp`.

The two-fluid model is selected through the key `model` of the input file:
- `all_topology`: all-topology model with interfacial velocity uI = Y1 u1 + Y2 u2, interfacial pressure pI = Y2 p1 + Y1 p2 and interfacial work (pu)I = Y1 p2 u1 + Y2 p1 u2;
- `bn`: Baer-Nunziato model with interfacial work pI uI. The closure is selected through the key `closure`: `u1p2` (uI = u1, pI = p2), `u2p1` (uI = u2, pI = p1) or `all_topology` (uI = Y1 u1 + Y2 u2, pI = (Y2 T2 p1 + Y1 T1 p2)/(Y1 T1 + Y2 T2)). In all cases the total entropy is conserved;
- `htc_bn`: hyperbolic thermodynamically compatible (HTC) model in Baer-Nunziato form (Ferrari et al., J. Comput. Phys. 521 (2025), eq. (70)), only in 1D. The interfacial velocity and pressure are those of the all-topology model, the phase entropies alpha_k rho_k s_k replace the phase energies and are transported with the mixture velocity, and the momentum equations contain the force f = rho Y1 Y2 (s1 dT1/dx - s2 dT2/dx). The force is switched off with `"force_f": false` (momentum equation of eq. (78b) of the same paper). By default (`"phase_energies": true`) the phase total energies alpha_k rho_k E_k are evolved instead of the entropies, with the interfacial work of the all-topology model and the additional sources u_k f and T_k d(rho Y1 Y2 w s_k)/dx, which are equivalent to the entropy transport for smooth solutions; with `"phase_energies": false` the entropies are evolved. In both cases the total energy is not conserved by the scheme.
- `htc`: HTC model in conservative form (Thomann and Dumbser, J. Sci. Comput. 97 (2023), without thermal impulses), only in 1D and at first order. The state is (alpha1, alpha1 rho1, rho V, alpha1 rho1 s1, alpha2 rho2, w, alpha2 rho2 s2), with V the mixture velocity and w = u1 - u2. The scheme is the one of the same paper: central flux, centred discretization of V dalpha1/dx, Rusanov viscosity and entropy productions which give back the dissipated energy. The Abgrall correction, which makes the scheme conserve the total energy at the semi-discrete level, is switched off with `"abgrall_correction": false`.
- `all_topology_htc`: all-topology model written in the variables of `htc` and solved with the same scheme, only in 1D and at first order. With respect to `htc`, the entropies alpha_k rho_k s_k are transported with the phase velocities u_k, the relative velocity equation contains the non-conservative product s1 dT1/dx - s2 dT2/dx (centred discretization, as for V dalpha1/dx), the energy flux is sum_k u_k (alpha_k rho_k E_k + alpha_k p_k) and the wave speed is max_k(|u_k| + c_k). For smooth solutions it is equivalent to `all_topology`; at shocks the entropy productions of the scheme replace the dissipation of the energy formulation. The Abgrall correction is switched off with `"abgrall_correction": false`.

For `htc_bn` and `htc` the results depend on the entropy constants `q_prime_k`, and the fastest wave speed is not bounded by |u_k| + c_k: the Rusanov viscosity and the time step employ |V| + |w| + the fast speed of the linearized system at w = 0.

Both phases follow the stiffened gas equation of state with parameters `gamma_k`, `pi_infty_k`, `q_infty_k`, `c_v_k` and the entropy constant `q_prime_k` (Le Metayer, Massoni, Saurel, International Journal of Thermal Sciences 43 (2004)), so that the specific entropy reads s_k = c_v_k log(v_k^(gamma_k - 1) (e_k - q_infty_k - pi_infty_k v_k)) + q_prime_k.

The simulation is launched passing the input file as first argument, e.g.

```bash
./two_fluid input_riemann_1d.json
```

Each value of the input file can be overwritten from the command line (see `./two_fluid --help`).

The test cases are stored in `include/test_cases/cases/`, one folder per test case with its header and its parameter file.
The test case is selected through the keys `test_case` and `test_case_param` of the input file.
To add a new test case:
1. create `include/test_cases/cases/my_case/my_case.hpp` (and `my_case.json`) implementing the interface `TestCase` of `include/test_cases/test_case.hpp`, namely the initialization of the conserved variables and the boundary conditions;
2. include it and add the corresponding branch in `include/test_cases/test_case_factory.hpp`.

Available test cases:
- `riemann_1d`: 1D Riemann problem, with parameters in `include/test_cases/cases/riemann_1d/`: `chs_2017.json` (test case 2 of CHS 2017, modified configuration, strong shock), `chs_2017_weak.json` (same with p_R = 500, default), `lochon_2016.json` (test case 2 of Lochon et al., ESAIM: M2AN 2016) and `ferrari_2026.json` (multiphase shock tube of Ferrari, Peshkov, Dumbser, arXiv:2610.23247, 2026). These files contain the initial and boundary conditions; the complete input files of each test case, with the domain, the final time and the parameters of the equations of state, are in the same folder (`input_chs_2017.json`, `input_lochon_2016_original.json`, `input_lochon_2016_modified_cv.json`, `input_ferrari_2026.json`), e.g.

```bash
./two_fluid include/test_cases/cases/riemann_1d/input_lochon_2016_original.json
```
