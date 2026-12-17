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

The test cases are currently being restructured.
