# Changelog

All notable changes to MIMICK.jl are documented in this file.

## [0.3.0] - 2026-04-08

### Bug Fixes

- **CSV parsing:** Replaced naive `split(line, ",")` with a proper `_split_csv_line` parser that handles double-quoted fields containing commas, consecutive empty fields, and trailing commas. Fixed data CSV files (`water_system.csv`, `christianson2021.csv`) that had incorrect column counts for barrierless single-product reactions.
- **Lennard-Jones potential guard:** `pair_potential_K` now returns 0 when `r <= 0` instead of computing an undefined `sigma/0` singularity (Energetics.jl).
- **Type-stable force vectors:** `pair_force_vector` and `local_force_vector` return `zero(SVector{3,T})` instead of untyped `SVector(0,0,0)` when distance is zero or beyond the cutoff.
- **Rotation barrier type error:** `_rotation_barrier_K` used an undefined type parameter `T`; replaced with `eltype(origin)` so the non-bond-window branch works correctly for all Simulation configurations.
- **Eager error evaluation:** `pair_epsilon_K` min-reference fallback used `something(value, error(...))` which eagerly evaluates `error()` in Julia regardless of whether the value is `nothing`. Replaced with a proper `=== nothing` check.
- **Grain relaxation performance:** `_relax_fixed_atoms!` now builds the cell list once per sweep instead of once per atom, reducing O(N^2) overhead to O(N).
- **Particle ID tracking in relaxation:** `_apply_relaxation!` in Dynamics.jl now re-locates particles by their unique ID after barrierless reactions, which can reorder the particles vector via deletions and insertions.

### New Features

- **Expanded test suite:** 253 unit and integration tests across 34 test sets, covering physical constants, CSV parsing, species databases, reaction networks, pair potentials, LJ potential/force, periodic boundaries, cell lists, bounding box, unit vector sampling, rotation, ray tracing, local potential optimization, vibrational frequency, quantum tunneling, grain builders, gas reservoirs, all three presets, event enumeration, multi-step runs, species counts, XYZ export, voxel porosity, TOML validation, TOML workflows, output bundles, and particle ID tracking.
- **Exported event kinds:** `Adsorption`, `Desorption`, `Diffusion`, and `ReactionEvent` enum values are now part of the public API.

### Data Files

- `data/networks/water_system.csv` and `data/networks/christianson2021.csv`: corrected field counts so every row has exactly 7 comma-separated fields matching the 7-column header.

## [0.2.0] - 2026-04-08

### Bug Fixes

- **Cell-list span calculation:** Fixed `span = maxs = max_corner - min_corner` to `span = max_corner - min_corner` (Geometry.jl).
- **Periodic cell wrapping:** Replaced raw modular arithmetic with `mod1()` for correct 1-based cell indices (Geometry.jl).
- **BFS porosity queue:** Fixed queue iteration to use a pointer instead of mutating the collection during iteration (Analysis.jl).
- **Cell-list caching:** Added `cell_list` keyword arguments to `desorption_energy_K`, `diffusion_paths`, `_rotation_barrier_K`, and `free_particle` to avoid redundant O(N) rebuilds during event enumeration.

### New Features

- **TOML validation:** `_validate_toml` checks scenario names, temperature ranges, alpha/beta bounds, and grain-size strings before simulation construction.
- **Progress logging:** `run!(sim; log_every=N)` prints event counts and simulation time at regular intervals.
- **`_find_particle_by_id` helper:** Safe particle lookup after vector mutations.

## [0.1.0] - 2026-04-08

- Initial implementation of the off-lattice kinetic Monte Carlo engine.
- Garrod (2013a), Clements et al. (2018), and Christianson & Garrod (2021) presets.
- Spherical and planar deposition geometry.
- Lennard-Jones pair potentials with shifted-force cutoff.
- Saddle-point diffusion, thermal and tunneling reaction probabilities.
- Amorphous shell and porous grain builders.
- XYZ export, snapshot CSV, voxel porosity analysis.
- TOML-driven simulation configuration.
