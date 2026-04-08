# MIMICK.jl

**Monte Carlo Interstellar Mantle Ice Chemistry Kinetics**

MIMICK.jl is an off-lattice kinetic Monte Carlo package for simulating interstellar grain-surface chemistry and ice formation. It reconstructs the main simulation workflows described by:

- **Garrod (2013a)** -- dark-cloud water chemistry on spherical grains
- **Clements et al. (2018)** -- water-ice deposition with non-thermal relaxation on periodic substrates
- **Christianson & Garrod (2021)** -- chemical kinetics on porous vs. non-porous carbon grains

The model tracks every molecule as an explicit 3D particle, uses Lennard-Jones binding, Gillespie event selection, saddle-point diffusion, and quantum tunneling through reaction barriers.

## Requirements

- Julia 1.10 or newer (validated on Julia 1.12)
- macOS, Linux, or Windows
- No external C or Fortran libraries

## Installation

Clone or download the repository and enter the project directory:

```bash
cd /path/to/MIMICK
```

Instantiate dependencies and run the test suite:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
```

To make the package available from any Julia environment:

```bash
julia -e 'using Pkg; Pkg.develop(path="/path/to/MIMICK")'
```

## Quick Start

### From a TOML configuration file

```bash
julia --project=. examples/run_from_config.jl examples/configs/garrod2013.toml
```

### From Julia directly

```julia
using MIMICK

sim = christianson2021_setup(
    porous = true,
    size = :medium,
    temperature_K = 10.0,
    gas_density_cm3 = 2.0e4,
    output_intervals = 25,
    random_seed = 35,
)

run!(sim)
save_run_outputs("output", sim; prefix = "christianson2021_medium_porous")
```

### Using a custom TOML

```toml
# my_simulation.toml
scenario = "clements2018"
seed = 42

[physics]
temperature_K = 15.0

[grain]
surface_nx = 20
surface_ny = 20
monolayers = 3

[run]
output_points = 50

[output]
directory = "results"
prefix = "my_deposition"
```

```bash
julia --project=. examples/run_from_config.jl my_simulation.toml
```

## Output Files

Each run produces three output files:

| File | Contents |
|------|----------|
| `*_final.xyz` | Final 3D structure -- open with OVITO, VMD, or PyMOL |
| `*_snapshots.csv` | Time series of species counts, density, and porosity |
| `*_summary.txt` | Human-readable summary of the final state |

## Repository Layout

```
src/            Core package code (10 modules)
data/           Species tables, reaction networks, pair potentials
examples/       Runnable paper-style examples and TOML configs
test/           253 unit and integration tests
docs/           Detailed tutorial and user guide
CHANGELOG.md    Version history
```

## Documentation

- **Tutorial:** [`docs/MIMICK_Tutorial.md`](docs/MIMICK_Tutorial.md) -- step-by-step guide with worked examples for all three paper setups, TOML configuration reference, visualization instructions, and API summary.
- **Changelog:** [`CHANGELOG.md`](CHANGELOG.md)

## Citation

If you use MIMICK in your research, please cite the underlying methods:

- R. T. Garrod, *ApJS* **217**, 25 (2013)
- A. R. Clements, S. Basu, J. Kalvans, *MNRAS* **475**, 2730 (2018)
- D. J. Christianson, R. T. Garrod, *ApJ* **913**, 163 (2021)

## License

Author: Saoud Baouche
