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

The spatial dimension is fixed at compile time in `two_fluid.cpp`.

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
- `riemann_1d`: 1D Riemann problem (parameters in `include/test_cases/cases/riemann_1d/riemann_1d.json`).
