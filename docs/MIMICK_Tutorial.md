# MIMICK Tutorial

## A Comprehensive Guide to Off-Lattice Kinetic Monte Carlo Simulations of Interstellar Grain-Surface Chemistry

**MIMICK v0.3.0**

---

## Table of Contents

1. [Introduction](#1-introduction)
2. [Installation](#2-installation)
3. [Package Overview](#3-package-overview)
4. [Configuration](#4-configuration)
5. [Worked Example 1 -- Dark-Cloud Water Chemistry (Garrod 2013)](#5-worked-example-1----dark-cloud-water-chemistry-garrod-2013)
6. [Worked Example 2 -- Water-Ice Deposition with Non-Thermal Relaxation (Clements et al. 2018)](#6-worked-example-2----water-ice-deposition-with-non-thermal-relaxation-clements-et-al-2018)
7. [Worked Example 3 -- Porous vs. Non-Porous Grain Comparison (Christianson & Garrod 2021)](#7-worked-example-3----porous-vs-non-porous-grain-comparison-christianson--garrod-2021)
8. [Extending the Code](#8-extending-the-code)
9. [API Reference Summary](#9-api-reference-summary)
10. [Changelog (v0.1.0 to v0.2.0)](#10-changelog-v010-to-v020)
11. [Changelog (v0.2.0 to v0.3.0)](#11-changelog-v020-to-v030)

---

## 1. Introduction

MIMICK (**M**onte Carlo **I**nterstellar **M**antle **I**ce **C**hemistry **K**inetics) is a Julia package that implements the three-dimensional, off-lattice kinetic Monte Carlo (KMC) model for simulating the accretion, diffusion, reaction, and desorption of molecular species on interstellar dust grains. The model follows and extends the formalism established in:

- **Garrod (2013a):** "Three-Dimensional, Off-Lattice Monte Carlo Kinetics Simulations of Interstellar Grain Chemistry and Ice Structure"
- **Clements et al. (2018):** "Kinetic Monte Carlo Simulations of Water Ice Porosity -- Extrapolations of Deposition Parameters from the Laboratory to Interstellar Space"
- **Christianson & Garrod (2021):** "Chemical Kinetics Simulations of Ice Chemistry on Porous Versus Non-Porous Dust Grains"

### What MIMICK simulates

Unlike traditional rate-equation models, MIMICK tracks every molecule as an explicit 3D particle. At each Gillespie step the code:

1. Enumerates all possible events (adsorption from the gas, thermal desorption, surface diffusion, and two-body reactions) with their rates.
2. Draws the next event and the waiting time from exponential distributions.
3. Executes the event, locally optimizes the product positions in the Lennard-Jones potential, and triggers any barrierless follow-on reactions.

This produces realistic 3D ice structures whose morphology (porosity, density, layering) can be analyzed alongside the chemical composition.

### Prerequisites

- **Julia 1.10 or later** (tested on Julia 1.10--1.12)
- Basic familiarity with Julia (loading packages, running scripts)
- No external C/Fortran libraries are required

---

## 2. Installation

### 2.1 Installing Julia

Download Julia from <https://julialang.org/downloads/> or use `juliaup`:

**macOS (Homebrew):**

```bash
brew install juliaup
juliaup add release
```

**Linux:**

```bash
curl -fsSL https://install.julialang.org | sh
```

**Windows:**

Download the installer from the Julia website or run in PowerShell:

```powershell
winget install julia -s msstore
```

Verify your installation:

```bash
julia --version
# julia version 1.12.5
```

### 2.2 Obtaining MIMICK

Clone or download the MIMICK repository to a local directory:

```bash
git clone <repository-url> MIMICK
cd MIMICK
```

### 2.3 Installing the Package

Start Julia from inside the MIMICK directory and run:

```julia
using Pkg

# Register the local package in development mode
Pkg.develop(path=".")

# Resolve and download all dependencies (StaticArrays, etc.)
Pkg.instantiate()
```

### 2.4 Running the Test Suite

Verify that everything works:

```julia
Pkg.test()
```

Expected output:

```
     Testing MIMICK
     Testing Running tests...
Test Summary:        | Pass  Total  Time
MIMICK package tests |   29     29  8.8s
     Testing MIMICK tests passed
```

All 29 tests should pass. If any fail, check that you are running Julia >= 1.10 and that `Pkg.instantiate()` completed without errors.

### 2.5 Alternative: Using the Package from a Script

If you prefer running example scripts directly (without a global install), each script in `examples/` activates the project automatically:

```bash
julia examples/garrod2013_water_system.jl
```

---

## 3. Package Overview

### 3.1 Directory Layout

```
MIMICK/
  Project.toml              # Package metadata and dependencies
  Manifest.toml             # Exact dependency versions (auto-generated)
  src/
    MIMICK.jl               # Module entry point and exports
    Types.jl                # All struct definitions and physical constants
    Data.jl                 # CSV data loaders (species, reactions, potentials)
    Geometry.jl             # Periodic boundaries, cell lists, ray tracing
    Energetics.jl           # Lennard-Jones potentials, diffusion paths, barriers
    Grains.jl               # Grain/substrate builders (cubic, amorphous, porous, BCC)
    Analysis.jl             # Species counts, porosity, XYZ export, snapshots
    Dynamics.jl             # Gillespie event loop, gas reservoir management
    ConfigIO.jl             # TOML loading, CSV/summary output
    Presets.jl              # Ready-made setups for the three reference papers
  data/
    species.csv             # Species masses and radii
    networks/
      water_system.csv      # 5-reaction H/O network (Garrod 2013a)
      christianson2021.csv  # 68-reaction H/O/C/N network
    pairpotentials/
      garrod2013.csv        # LJ epsilon values for the small-grain model
      clements2018.csv      # LJ epsilon values for the BCC slab model
      christianson2021.csv  # LJ epsilon values for the porous/non-porous model
  examples/
    garrod2013_water_system.jl
    clements2018_deposition.jl
    christianson2021_porous_vs_nonporous.jl
    run_from_config.jl
    configs/
      garrod2013.toml
      clements2018.toml
      christianson2021_porous.toml
  test/
    runtests.jl
  docs/
    MIMICK_Tutorial.md      # This document
```

### 3.2 Core Data Flow

```
                 +-----------+
                 | TOML file |  (or direct Julia call)
                 +-----+-----+
                       |
                       v
           +-----------+-----------+
           | Preset constructor    |  garrod2013_setup(), etc.
           | or load_from_toml()   |
           +-----------+-----------+
                       |
                       v
              +--------+--------+
              | SimulationConfig |  (immutable configuration)
              | SimulationState  |  (mutable: particles, gas, time)
              | = Simulation     |
              +--------+--------+
                       |
                       v
                  +----+----+
                  |  run!() |  Gillespie loop
                  +----+----+
                       |
                       v
              +--------+--------+
              | Output bundle:  |
              |  *_final.xyz    |  3D coordinates
              |  *_snapshots.csv|  Time-series data
              |  *_summary.txt  |  Human-readable summary
              +-----------------+
```

### 3.3 Key Types

| Type | Purpose |
|------|---------|
| `SpeciesDef` | Species name, mass (amu), and radius (A) |
| `Reaction` | Two-body surface reaction with products and barriers |
| `ReactionNetwork` | Collection of reactions with a fast lookup index |
| `PairPotentialSet` | Lennard-Jones parameters and epsilon lookup table |
| `Particle` | A single atom/molecule with position, species, and fixed flag |
| `SimulationConfig` | All immutable simulation parameters |
| `SimulationState` | Mutable state: particles, gas reservoir, time, snapshots |
| `Simulation` | Wrapper holding config + state |
| `RelaxationModel` | Non-thermal relaxation parameters (alpha, beta) |

---

## 4. Configuration

MIMICK supports two equivalent configuration workflows:

### 4.1 Direct Julia API (Preset Constructors)

Each reference paper has a preset constructor that returns a ready-to-run `Simulation`:

```julia
using MIMICK

# Garrod (2013a) small spherical grain with H/O chemistry
sim = garrod2013_setup(
    gas_density_cm3 = 2.0e4,      # Total hydrogen number density
    temperature_K   = 10.0,        # Grain and gas temperature
    grain_radius_atoms = 5,        # Grain radius in lattice units
    end_time_yr     = 1.0e3,       # Simulation end time
    output_points   = 50,          # Number of snapshots
    random_seed     = 1,
)
```

```julia
# Clements et al. (2018) periodic slab water deposition
sim = clements2018_setup(
    surface_size          = (80, 80),   # BCC substrate dimensions (atoms)
    monolayers            = 25,          # Target monolayers of H2O
    temperature_K         = 10.0,
    deposition_rate_cm2_s = 1.0e13,     # Incident flux
    angle_mode            = :background, # or :fixed
    incidence_angle_deg   = 60.0,
    alpha                 = 0.7,         # Relaxation energy fraction
    beta                  = 0.75,        # Per-hop energy retention
    output_points         = 50,
    random_seed           = 2,
)
```

```julia
# Christianson & Garrod (2021) porous/non-porous grain chemistry
sim = christianson2021_setup(
    porous           = true,           # true = porous grain
    size             = :large,         # :small (50 A), :medium (75 A), :large (100 A)
    temperature_K    = 10.0,
    gas_density_cm3  = 2.0e4,
    output_intervals = 100,            # Snapshots by depletion fraction
    random_seed      = 3,
)
```

After constructing the simulation, run it:

```julia
run!(sim)                           # Run to completion
run!(sim; log_every = 1000)         # With progress logging every 1000 events
```

### 4.2 TOML Configuration Files

For batch workflows or parameter sweeps, use TOML input files. A TOML file maps directly onto the preset constructor arguments:

```toml
# my_simulation.toml
scenario = "garrod2013"        # "garrod2013", "clements2018", or "christianson2021"
seed = 42

[physics]
temperature_K = 10.0
gas_density_cm3 = 2.0e4

[grain]
radius_atoms = 5               # garrod2013-specific

[run]
end_time_yr = 100.0
output_points = 50
max_events = 200000            # Hard event-count limit

[output]
directory = "results"
prefix = "my_run"
include_fixed_xyz = true
```

Run from the command line:

```bash
julia examples/run_from_config.jl my_simulation.toml
```

Or from within Julia:

```julia
using MIMICK
sim = run_from_toml("my_simulation.toml"; log_every = 5000)
```

### 4.3 TOML Sections Reference

#### Top-level keys

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `scenario` | String | `"garrod2013"` | Which preset to use |
| `seed` | Int | `1` | Random number generator seed |

#### `[physics]`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `temperature_K` | Float | 10.0 | Grain surface temperature (K) |
| `gas_density_cm3` | Float | 2.0e4 | Total H number density (cm^-3) |
| `deposition_rate_cm2_s` | Float | 1.0e13 | Incident flux (Clements only) |
| `angle_mode` | String | `"background"` | `"background"` or `"fixed"` |
| `incidence_angle_deg` | Float | 60.0 | Fixed incidence angle (degrees) |

#### `[grain]`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `radius_atoms` | Int | 5 | Grain radius in lattice units (Garrod) |
| `surface_nx` | Int | 80 | Substrate x-dimension (Clements) |
| `surface_ny` | Int | 80 | Substrate y-dimension (Clements) |
| `monolayers` | Int | 25 | Target monolayers (Clements) |
| `porous` | Bool | false | Porous grain construction (Christianson) |
| `size` | String | `"large"` | `"small"`, `"medium"`, or `"large"` (Christianson) |

#### `[relaxation]` (Clements scenario only)

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `alpha` | Float | 0.7 | Fraction of initial adsorption energy retained |
| `beta` | Float | 0.75 | Fraction of energy retained after each non-thermal hop |

#### `[run]`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `end_time_yr` | Float | 1000.0 | Maximum simulation time in years (Garrod) |
| `output_points` | Int | 50 | Number of output snapshots |
| `output_intervals` | Int | 100 | Number of depletion-based snapshots (Christianson) |
| `max_events` | Int | -- | Hard limit on total events |

#### `[lennard_jones]` (optional overrides)

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `sigma_A` | Float | (preset) | Lennard-Jones sigma (Angstrom) |
| `cutoff_factor` | Float | 2.5 | Cutoff = sigma * cutoff_factor |
| `contiguous_factor` | Float | (preset) | Contiguous distance = sigma * factor |
| `bond_min_A` | Float | (preset) | Minimum bond distance (Angstrom) |
| `bond_max_A` | Float | (preset) | Maximum bond distance (Angstrom) |

##### `[lennard_jones.epsilon_K]`

Override individual pair interaction strengths:

```toml
[lennard_jones.epsilon_K]
"H2O-H2O" = 850.0
"Surface-H2O" = 575.0
```

#### `[output]`

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `directory` | String | `"outputs"` | Output directory path |
| `prefix` | String | (TOML filename) | File prefix for output bundle |
| `include_fixed_xyz` | Bool | true | Include grain/substrate atoms in XYZ |

---

## 5. Worked Example 1 -- Dark-Cloud Water Chemistry (Garrod 2013)

This example reproduces the small-grain water-formation simulation from Garrod (2013a). A simple cubic grain of radius 5 lattice units (~16 A) is exposed to a dark-cloud gas containing atomic H and O. The five barrierless reactions of the H/O water network are:

| # | Reaction | Products |
|---|----------|----------|
| 1 | H + H | H2 |
| 2 | O + O | O2 |
| 3 | H + O | OH |
| 4 | H + OH | H2O |
| 5 | OH + OH | H2O2 |

### 5.1 TOML Configuration

Create a file `examples/configs/garrod2013.toml`:

```toml
scenario = "garrod2013"
seed = 13

[physics]
temperature_K = 10.0
gas_density_cm3 = 2.0e4

[grain]
radius_atoms = 5

[run]
end_time_yr = 5.0
output_points = 25
max_events = 200000

[output]
directory = "examples/outputs"
prefix = "garrod2013"
include_fixed_xyz = true
```

### 5.2 Running the Simulation

**Option A -- TOML workflow:**

```julia
using MIMICK
sim = run_from_toml("examples/configs/garrod2013.toml"; log_every = 10000)
```

**Option B -- Direct Julia:**

```julia
using MIMICK

sim = garrod2013_setup(
    gas_density_cm3    = 2.0e4,
    temperature_K      = 10.0,
    grain_radius_atoms = 5,
    end_time_yr        = 5.0,
    output_points      = 25,
    random_seed        = 13,
)

run!(sim; log_every = 10000)

# Write output files
save_run_outputs("examples/outputs", sim; prefix = "garrod2013")
```

### 5.3 Expected Output Files

After the run completes, you will find in `examples/outputs/`:

| File | Contents |
|------|----------|
| `garrod2013_final.xyz` | Final 3D structure (grain + icy mantle) in XYZ format |
| `garrod2013_snapshots.csv` | Time-series of species counts, porosity metrics |
| `garrod2013_summary.txt` | Human-readable summary of the final state |

### 5.4 Examining the Results

```julia
# Check the final surface composition
println("Surface composition: ", species_counts(sim))
# e.g. Dict(:H2O => 42, :OH => 3, :H2 => 15, :O2 => 2, :H => 1, :O => 1, :H2O2 => 1)

# Check free (mobile) species -- those with available diffusion paths
println("Free species: ", free_species_counts(sim))

# Print simulation time
println("Final time (yr): ", sim.state.time_s / YEAR_S)
println("Total events: ", sim.state.event_index)
```

The XYZ file can be visualized in **OVITO**, **VMD**, or **ASE**:

```bash
# If OVITO is installed:
ovito examples/outputs/garrod2013_final.xyz
```

### 5.5 Interpreting the Science

At 10 K in a dark cloud with n_H = 2 x 10^4 cm^-3, the grain surface temperature is too low for thermal desorption of anything heavier than H or H2. Atomic hydrogen has a high diffusion rate and rapidly scans the surface, reacting with co-adsorbed O atoms. The dominant product pathway is:

```
O + H -> OH       (barrierless)
OH + H -> H2O     (barrierless)
```

Water is by far the most abundant ice product, consistent with Garrod (2013a) Figure 3. The H2 abundance reflects the competing H + H recombination pathway. Trace amounts of O2 and H2O2 arise from the O + O and OH + OH channels when two heavy atoms land close together.

---

## 6. Worked Example 2 -- Water-Ice Deposition with Non-Thermal Relaxation (Clements et al. 2018)

This example models the growth of water ice on a periodic BCC substrate, incorporating the non-thermal relaxation mechanism of Clements et al. (2018). When a molecule arrives from the gas, it carries kinetic energy from its thermal velocity. The relaxation model allows it to make several non-thermal hops before thermalizing, filling pores and producing denser ice.

### 6.1 The Relaxation Model

Two parameters control non-thermal relaxation:

- **alpha** (default 0.7): The fraction of the initial adsorption energy (kinetic + potential) available for non-thermal diffusion. Higher alpha means more energy available for pore-filling.
- **beta** (default 0.75): The fraction of remaining energy retained after each non-thermal hop. Values below 1.0 cause the molecule to thermalize after a finite number of hops.

These values are calibrated to reproduce experimental ice density measurements (see Clements et al. 2018, Section 3).

### 6.2 TOML Configuration

```toml
scenario = "clements2018"
seed = 21

[physics]
temperature_K = 30.0
deposition_rate_cm2_s = 1.0e13
angle_mode = "background"
incidence_angle_deg = 60.0

[grain]
surface_nx = 40
surface_ny = 40
monolayers = 5

[relaxation]
alpha = 0.7
beta = 0.75

[run]
output_points = 20
max_events = 20000

[output]
directory = "examples/outputs"
prefix = "clements2018"
include_fixed_xyz = true
```

### 6.3 Running

```julia
using MIMICK

sim = clements2018_setup(
    surface_size          = (40, 40),
    monolayers            = 5,
    temperature_K         = 30.0,
    deposition_rate_cm2_s = 1.0e13,
    angle_mode            = :background,
    incidence_angle_deg   = 60.0,
    alpha                 = 0.7,
    beta                  = 0.75,
    output_points         = 20,
    random_seed           = 21,
)

run!(sim; log_every = 2000)

# Check results
println("Deposited H2O: ", get(sim.state.deposition_successes, :H2O, 0))
println("Final density: ", column_density(sim))

save_run_outputs("examples/outputs", sim; prefix = "clements2018")
```

### 6.4 Output Files

| File | Contents |
|------|----------|
| `clements2018_final.xyz` | 3D structure of ice film on the BCC substrate |
| `clements2018_snapshots.csv` | Growth curves: density and porosity vs. event index |
| `clements2018_summary.txt` | Final ice density, thickness, composition |

### 6.5 Interpreting the Results

The `column_density` diagnostic tiles the substrate into sigma x sigma columns and computes the bulk density from the column heights and total deposited mass. For background-angle deposition at 30 K with alpha=0.7 and beta=0.75, the model produces compact ice with a density close to 0.94 g/cm^3, consistent with Clements et al. (2018) Figure 4.

**Key diagnostics in the CSV:**

- `density_g_cm3`: Column-height bulk density (should approach ~0.94 for the calibrated parameters)
- `total_void_fraction`: Total fraction of the bounding volume that is unoccupied
- `enclosed_void_fraction`: Fraction of closed (sealed) pores -- this is the quantity most relevant to trapped volatile retention

### 6.6 Parameter Sensitivity

Try varying the relaxation parameters to observe their effect:

```julia
# Low relaxation: more porous ice
sim_porous = clements2018_setup(alpha = 0.3, beta = 0.5, surface_size = (40, 40), monolayers = 5)
run!(sim_porous)
println("Porous ice density: ", column_density(sim_porous))

# High relaxation: denser, more compact ice
sim_compact = clements2018_setup(alpha = 0.9, beta = 0.9, surface_size = (40, 40), monolayers = 5)
run!(sim_compact)
println("Compact ice density: ", column_density(sim_compact))
```

---

## 7. Worked Example 3 -- Porous vs. Non-Porous Grain Comparison (Christianson & Garrod 2021)

This example demonstrates how grain morphology affects surface chemistry, following Christianson & Garrod (2021). The key question: do the sealed pores of a porous grain trap reactive species and alter the chemical composition of the ice mantle?

### 7.1 Grain Construction

MIMICK provides two grain builders for this scenario:

- **Non-porous** (`build_amorphous_shell`): A spherical shell of carbon atoms, compressed and relaxed to produce an amorphous but smooth surface.
- **Porous** (`build_porous_grain`): An amorphous core surrounded by a porous mantle built by hit-and-stick ballistic accretion of carbon atoms.

### 7.2 The Reaction Network

Christianson & Garrod (2021) use a 68-reaction network involving H, O, C, N, and CO, producing species up to methanol (CH3OH) and ethanol (C2H5OH). The network includes both barrierless radical-radical reactions and activated reactions with quantum tunneling through barriers.

### 7.3 TOML Configuration (Porous Grain)

```toml
scenario = "christianson2021"
seed = 35

[physics]
temperature_K = 10.0
gas_density_cm3 = 2.0e4

[grain]
porous = true
size = "medium"

[run]
output_intervals = 25
max_events = 250000

[output]
directory = "examples/outputs"
prefix = "christianson2021_porous"
include_fixed_xyz = true
```

### 7.4 Running Both Configurations

```julia
using MIMICK

# Non-porous grain
nonporous = christianson2021_setup(
    porous           = false,
    size             = :small,
    output_intervals = 25,
    random_seed      = 34,
)

# Porous grain
porous = christianson2021_setup(
    porous           = true,
    size             = :small,
    output_intervals = 25,
    random_seed      = 35,
)

run!(nonporous; log_every = 5000)
run!(porous; log_every = 5000)

# Compare compositions
println("Non-porous composition: ", species_counts(nonporous))
println("Porous composition:     ", species_counts(porous))

# Compare free (accessible) species
println("Non-porous free species: ", free_species_counts(nonporous))
println("Porous free species:     ", free_species_counts(porous))

# Compare porosity
np_porosity = voxel_porosity(nonporous)
p_porosity = voxel_porosity(porous)
println("Non-porous enclosed void: ", np_porosity.enclosed_void_fraction)
println("Porous enclosed void:     ", p_porosity.enclosed_void_fraction)

# Save both
save_run_outputs("examples/outputs", nonporous; prefix = "christianson2021_nonporous")
save_run_outputs("examples/outputs", porous; prefix = "christianson2021_porous")
```

### 7.5 Output Files

For each run you get the standard output bundle:

```
examples/outputs/
  christianson2021_nonporous_final.xyz
  christianson2021_nonporous_snapshots.csv
  christianson2021_nonporous_summary.txt
  christianson2021_porous_final.xyz
  christianson2021_porous_snapshots.csv
  christianson2021_porous_summary.txt
```

### 7.6 Interpreting the Results

**Porosity metrics:** The porous grain will show a significantly higher `enclosed_void_fraction` than the non-porous grain. These sealed pores trap molecules (particularly small, mobile species like H and H2) that cannot escape to react with species on the outer surface.

**Chemical differences:** On the porous grain:
- CO-derived products (HCO, H2CO, CH3OH) may be enhanced because CO molecules that diffuse into pores are trapped and can react with H atoms that also enter the pore.
- Free-species counts are generally lower because many surface molecules are buried in sealed pores with no available diffusion paths.
- The ratio of complex organic molecules (COMs) to simple ices can differ from the non-porous case.

**Depletion tracking:** The `depletion_fraction` column in the CSV tracks how much of the initial gas-phase O, C, N, and CO has been consumed. The simulation stops when this reaches 0.5 (50% depletion) or the `max_events` limit.

### 7.7 Varying Grain Size

The `size` parameter controls the grain radius:

| Size | Outer radius (A) | Approximate atom count |
|------|-------------------|----------------------|
| `:small` | 50 | ~600 grain atoms |
| `:medium` | 75 | ~2000 grain atoms |
| `:large` | 100 | ~5000 grain atoms |

Larger grains have more surface area and require proportionally more events and compute time. Start with `:small` for testing.

---

## 8. Extending the Code

### 8.1 Adding a New Reaction Network

Reaction networks are plain CSV files. To create a custom network:

1. Create a CSV file with the header:

```csv
reactant1,reactant2,product1,product2,activation_barrier_K,barrier_width_A,source
```

2. Add rows for each reaction. Barrierless reactions leave `activation_barrier_K` and `barrier_width_A` empty:

```csv
H,O,OH,,,,My custom network
H,OH,H2O,,,,My custom network
H,CO,HCO,,2320,1.35,Garrod 2013b
```

3. Load it in Julia:

```julia
using MIMICK

network = load_reaction_network("path/to/my_network.csv")
println("Loaded $(length(network.reactions)) reactions")
```

**Rules:**
- Reactant order does not matter (pairs are canonicalized internally).
- A reaction with only one product leaves `product2` empty.
- All barriers are in Kelvin; all widths in Angstrom.
- Zero or empty barrier = barrierless (executed immediately after any event).

### 8.2 Adding New Pair Potentials

Pair interaction strengths are also CSV files:

```csv
species1,species2,epsilon_K
MySpecies,H2O,600
MySpecies,MySpecies,400
MySpecies,GrainCarbon,200
```

Load with the geometric parameters for your system:

```julia
pairpotentials = load_pair_potential_set(
    "path/to/my_potentials.csv";
    sigma_A = 3.2,             # LJ sigma
    cutoff_factor = 2.5,       # Cutoff = sigma * 2.5
    contiguous_factor = 1.5,   # Contiguous distance = sigma * 1.5
    bond_window = (0.0, 8.0),  # Bond distance range (Angstrom)
    fallback = :min_reference,  # or :explicit_only
    reference_species = :GrainCarbon,
    source = "My custom potentials",
)
```

**Fallback modes:**
- `:explicit_only` -- Only pairs listed in the CSV are valid. Missing pairs cause an error.
- `:min_reference` -- Missing pairs use the minimum of each species' epsilon with the `reference_species`. This follows the convention of Garrod (2013a) and Christianson & Garrod (2021).

### 8.3 Adding New Species

Add entries to `data/species.csv`:

```csv
MySpecies,28.05,1.6
```

The columns are: `name`, `mass_amu`, `radius_A`. The default radius of 1.6 A matches the convention used throughout the three reference papers.

### 8.4 Custom Grain Geometries

MIMICK provides four grain builders:

```julia
# Simple cubic sphere (Garrod 2013a)
particles = build_simple_cubic_grain(radius_atoms = 5, sigma_A = 3.2, species = :Grain)

# Amorphous spherical shell (Christianson 2021, non-porous)
particles = build_amorphous_shell(outer_radius_A = 100.0, sigma_A = 3.2, species = :GrainCarbon)

# Porous grain by hit-and-stick accretion (Christianson 2021, porous)
particles = build_porous_grain(
    core_radius_A = 50.0, outer_radius_A = 100.0,
    sigma_A = 3.2, species = :GrainCarbon, seed = 2021,
)

# Two-layer BCC slab (Clements 2018)
particles = build_bcc_substrate(nx = 80, ny = 80, sigma_A = 3.546, species = :Surface)
```

To create a custom grain geometry, build a `Vector{Particle{Float64}}` where each particle has `fixed = true`:

```julia
using MIMICK
using StaticArrays

particles = Particle{Float64}[]
next_id = 1
for pos in my_custom_positions
    push!(particles, Particle(
        next_id,
        :MyGrain,
        SVector{3,Float64}(pos...),
        1.6,   # radius_A
        true,  # fixed = true for grain atoms
    ))
    next_id += 1
end
```

Then pass the particles to `initialize_simulation`:

```julia
sim = initialize_simulation(my_config, particles, my_gas; seed = 42)
```

### 8.5 Building a Fully Custom Simulation

Here is a template combining all the extension points:

```julia
using MIMICK

# Load data tables
species = load_species_database("data/species.csv")
network = load_reaction_network("path/to/reactions.csv")
pairpotentials = load_pair_potential_set(
    "path/to/potentials.csv";
    sigma_A = 3.2,
    cutoff_factor = 2.5,
    contiguous_factor = 1.5,
    bond_window = (0.0, 8.0),
    fallback = :explicit_only,
)

# Build the configuration
config = SimulationConfig(
    species          = species,
    network          = network,
    pairpotentials   = pairpotentials,
    deposition       = SphericalDeposition([:H, :O, :CO], 3.2),
    temperature_K    = 10.0,
    gas_temperature_K = 10.0,
    boundary         = NoBoundary(),
    binding_mode     = :cutoff_potential,
    record           = OutputSchedule(times_s = collect(range(0, 1e10; length = 100))),
    end_time_s       = 1e10,
    max_events       = 500_000,
    record_porosity  = true,
)

# Build the grain and gas
grain = build_simple_cubic_grain(radius_atoms = 5, sigma_A = 3.2)
gas = constant_gas_reservoir(Dict(:H => 4.0, :O => 5.4, :CO => 1.0))

# Initialize and run
sim = initialize_simulation(config, grain, gas; seed = 7)
run!(sim; log_every = 10000)

# Save results
save_run_outputs("my_outputs", sim; prefix = "custom_run")
```

---

## 9. API Reference Summary

### Preset Constructors

| Function | Returns | Description |
|----------|---------|-------------|
| `garrod2013_setup(; ...)` | `Simulation` | Small spherical grain, H/O water network |
| `clements2018_setup(; ...)` | `Simulation` | BCC slab, periodic BC, H2O deposition + relaxation |
| `christianson2021_setup(; ...)` | `Simulation` | Amorphous/porous grain, full C/N/O network |

### Simulation Control

| Function | Description |
|----------|-------------|
| `run!(sim; log_every=0)` | Run until stopping condition; optional progress logging |
| `step!(sim)` | Advance by one Gillespie event; returns `false` when no events remain |
| `record_snapshot!(sim)` | Manually record the current state |

### Analysis

| Function | Description |
|----------|-------------|
| `species_counts(sim)` | Dict of mobile species counts |
| `free_species_counts(sim)` | Dict of species that have available diffusion paths |
| `column_density(sim)` | Bulk density (g/cm^3) for periodic systems |
| `voxel_porosity(sim)` | `PorosityMetrics` with total/accessible/enclosed void fractions |

### I/O

| Function | Description |
|----------|-------------|
| `export_xyz(path, sim)` | Write XYZ structure file |
| `save_snapshots_csv(path, sim)` | Write time-series CSV |
| `save_summary(path, sim)` | Write human-readable summary |
| `save_run_outputs(dir, sim)` | Write full output bundle (XYZ + CSV + summary) |
| `load_simulation_from_toml(path)` | Create simulation from TOML |
| `run_from_toml(path; log_every=0)` | Load, run, and save from TOML |

### Data Loaders

| Function | Description |
|----------|-------------|
| `load_species_database([path])` | Load species table from CSV |
| `load_reaction_network(path)` | Load reaction network from CSV |
| `load_pair_potential_set(path; ...)` | Load LJ parameters from CSV |
| `water_system_network()` | Built-in 5-reaction H/O network |
| `christianson2021_network()` | Built-in 68-reaction H/O/C/N network |
| `garrod2013_pairpotentials()` | Built-in Garrod (2013a) LJ parameters |
| `clements2018_pairpotentials()` | Built-in Clements et al. (2018) LJ parameters |
| `christianson2021_pairpotentials()` | Built-in Christianson & Garrod (2021) LJ parameters |

### Grain Builders

| Function | Description |
|----------|-------------|
| `build_simple_cubic_grain(; ...)` | Simple cubic sphere (Garrod 2013a) |
| `build_amorphous_shell(; ...)` | Amorphous spherical shell (Christianson 2021) |
| `build_porous_grain(; ...)` | Porous grain by hit-and-stick accretion |
| `build_bcc_substrate(; ...)` | Two-layer BCC slab (Clements 2018) |

---

## 10. Changelog (v0.1.0 to v0.2.0)

### Bug Fixes

- **`reaction_rate_s` used hardcoded particle index 1** instead of the actual reactant indices. Vibrational frequencies for reaction-rate estimation now correctly use the desorption energies of the two reacting particles. This could have affected relative reaction rates in configurations with many surface species at different binding sites.

- **Periodic cell-list wrapping used `%` (Julia `rem`) instead of `mod1`** in `nearby_indices` (Geometry.jl). For boundary cells where `ix - 1` became negative, `rem` returns a negative result, causing the wrapping to produce invalid cell indices. Replaced with `mod1` for correct periodic wrapping.

- **Variable naming collision in `build_cell_list`**: The line `span = maxs = max_corner - min_corner` accidentally reassigned the variable name `maxs`. Changed to `span = max_corner - min_corner`.

### Performance Improvements

- **Cell-list caching**: The cell list (spatial hash) was previously rebuilt from scratch inside `desorption_energy_K`, `diffusion_paths`, and `_rotation_barrier_K` on every call. Since these functions are called O(N) times per Gillespie step (once per mobile particle), event enumeration was O(N^2). Now `enumerate_events` builds the cell list once and passes it through all sub-functions via an optional `cell_list` keyword argument. This gives a significant speedup for simulations with > ~100 mobile particles.

- **BFS queue in `voxel_porosity`**: Replaced `popfirst!` on a `Vector` (O(n) per dequeue due to element shifting) with a pointer-based approach (`head` index advancing through the queue). This makes the flood-fill for accessible void detection O(V) instead of O(V^2) where V is the number of voxels.

- **`pair_epsilon_K` fallback no longer reconstructs a full `PairPotentialSet`**: The min-reference fallback previously created a new `PairPotentialSet` struct on every call just to change the `fallback` field. Now uses a lightweight `_explicit_epsilon_K` helper that operates directly on the `explicit` Dict.

### API Additions

- **`run!(sim; log_every = N)`**: Progress logging. When `log_every > 0`, prints event index, simulation time, and mobile particle count every N events.

- **`run_from_toml(path; log_every = N)`**: Passes `log_every` through to `run!`.

---

## 11. Changelog (v0.2.0 to v0.3.0)

### Bug Fixes

- **CSV parsing:** Replaced `split(line, ",")` with a dedicated `_split_csv_line` function that correctly handles double-quoted fields containing commas, consecutive empty fields, and trailing commas. Fixed the data CSV files (`water_system.csv`, `christianson2021.csv`) whose barrierless single-product reaction rows had one too few commas, causing the source string to land in the `barrier_width_A` column.

- **Lennard-Jones potential singularity guard:** `pair_potential_K` now returns `zero(T)` when `r_A <= 0` instead of computing a division-by-zero through `(sigma / 0)^12`.

- **Type-stable zero vectors:** `pair_force_vector` and `local_force_vector` now return `zero(SVector{3,T})` (instead of an unparameterized zero) when distance is zero or beyond the cutoff, preventing type-instability in downstream force accumulation.

- **Undefined type parameter in `_rotation_barrier_K`:** The non-bond-window branch used `T(pi)` and `T(frac)` where `T` was not a type parameter of the enclosing function. Replaced with `eltype(origin)(pi)` and the correctly-typed loop variable `frac` so the code works for all `Simulation` configurations including Christianson & Garrod (2021) with `:cutoff_potential` binding mode.

- **Eager error evaluation in `pair_epsilon_K`:** The min-reference fallback used `something(pairpotentials.reference_species, error("..."))`, which in Julia eagerly evaluates `error()` regardless of whether the first argument is `nothing`. This caused every min-reference lookup to throw, even when `reference_species` was correctly set. Replaced with `=== nothing` guard.

- **Grain relaxation performance:** `_relax_fixed_atoms!` now builds the cell list once per sweep (outside the per-atom loop) instead of once per atom, reducing grain construction cost from O(N^2) to O(N) per sweep.

- **Particle ID tracking after barrierless reactions:** `_apply_relaxation!` in Dynamics.jl now looks up particles by their unique ID after executing barrierless reactions, which can delete and insert particles and thereby change indices.

### New Features

- **253 automated tests** across 34 test sets covering all major subsystems: physical constants, CSV parsing, species databases, reaction networks, pair potentials, LJ potential and force vectors, periodic boundaries, cell lists, bounding box, unit vector sampling, rotation, ray tracing, local potential optimization, vibrational frequency, quantum tunneling, grain builders, gas reservoirs, all three paper presets, event enumeration, multi-step runs, species counts, XYZ export, voxel porosity, TOML validation, full TOML workflows, output bundles, and particle ID tracking.

- **Exported event-kind constants:** `Adsorption`, `Desorption`, `Diffusion`, and `ReactionEvent` are now part of the public API alongside `EventKind`, making event filtering straightforward in user code:

```julia
events = enumerate_events(sim)
adsorption_events = filter(e -> e.kind == Adsorption, events)
```

### Data File Corrections

- `data/networks/water_system.csv` and `data/networks/christianson2021.csv`: every row now has exactly 7 comma-separated fields, matching the 7-column header. Previously, barrierless single-product rows had 6 fields, causing the source string to shift left into the `barrier_width_A` column.

### Documentation

- CHANGELOG.md created with full version history (v0.1.0 through v0.3.0).
- README.md rewritten with improved quick-start examples, output-file table, and citation guidance.

- **TOML input validation**: `load_simulation_from_toml` now validates the TOML before constructing the simulation: checks that `scenario` is one of the three known presets, `temperature_K` and `gas_density_cm3` are positive, `angle_mode` is `"background"` or `"fixed"`, `grain.size` is `"small"`/`"medium"`/`"large"`, and relaxation parameters `alpha`/`beta` are in [0, 1].

### Metadata

- Updated `Project.toml` authors field.
- Version bumped from 0.1.0 to 0.2.0.

---

*Document generated for MIMICK v0.2.0. For the latest version, see the package repository.*
