"""
    save_snapshots_csv(path, sim)

Write the recorded snapshot history to a flat CSV table. Each row
contains global diagnostics plus per-species surface and free-surface
counts so the results may be post-processed in Julia, Python, or a
spreadsheet without loading the package.
"""
function save_snapshots_csv(path::AbstractString, sim::Simulation)
    snapshots = sim.state.snapshots
    species_names = sort!(collect(keys(sim.config.species)); by = String)
    open(path, "w") do io
        cols = String[
            "time_s",
            "event_index",
            "depletion_fraction",
            "density_g_cm3",
            "total_void_fraction",
            "enclosed_void_fraction",
        ]
        append!(cols, ["count_" * String(sp) for sp in species_names])
        append!(cols, ["free_" * String(sp) for sp in species_names])
        println(io, join(cols, ","))
        for snap in snapshots
            row = String[
                string(snap.time_s),
                string(snap.event_index),
                string(snap.depletion_fraction),
                string(snap.density_g_cm3),
                string(snap.total_void_fraction),
                string(snap.enclosed_void_fraction),
            ]
            append!(row, [string(get(snap.species_counts, sp, 0)) for sp in species_names])
            append!(row, [string(get(snap.free_species_counts, sp, 0)) for sp in species_names])
            println(io, join(row, ","))
        end
    end
    path
end

"""
    save_summary(path, sim)

Write a short human-readable summary of the final state of a simulation,
including composition, free-species counts, and the last recorded
structural diagnostics.
"""
function save_summary(path::AbstractString, sim::Simulation)
    final_counts = species_counts(sim)
    final_free = free_species_counts(sim)
    last_snapshot = isempty(sim.state.snapshots) ? nothing : sim.state.snapshots[end]
    open(path, "w") do io
        println(io, "MIMICK simulation summary")
        println(io, "time_s = ", sim.state.time_s)
        println(io, "time_yr = ", sim.state.time_s / YEAR_S)
        println(io, "event_index = ", sim.state.event_index)
        if last_snapshot !== nothing
            println(io, "depletion_fraction = ", last_snapshot.depletion_fraction)
            println(io, "density_g_cm3 = ", last_snapshot.density_g_cm3)
            println(io, "total_void_fraction = ", last_snapshot.total_void_fraction)
            println(io, "enclosed_void_fraction = ", last_snapshot.enclosed_void_fraction)
        end
        println(io)
        println(io, "[final_species_counts]")
        for sp in sort!(collect(keys(final_counts)); by = String)
            println(io, string(sp), " = ", final_counts[sp])
        end
        println(io)
        println(io, "[final_free_species_counts]")
        for sp in sort!(collect(keys(final_free)); by = String)
            println(io, string(sp), " = ", final_free[sp])
        end
    end
    path
end

"""
    save_run_outputs(directory, sim; prefix = "run", include_fixed_xyz = true)

Write the main output bundle for a run: the final 3D coordinates as XYZ,
the snapshot history as CSV, and a plain-text summary file.
"""
function save_run_outputs(
    directory::AbstractString,
    sim::Simulation;
    prefix::AbstractString = "run",
    include_fixed_xyz::Bool = true,
)
    mkpath(directory)
    xyz = export_xyz(joinpath(directory, prefix * "_final.xyz"), sim; include_fixed = include_fixed_xyz)
    csv = save_snapshots_csv(joinpath(directory, prefix * "_snapshots.csv"), sim)
    summary = save_summary(joinpath(directory, prefix * "_summary.txt"), sim)
    (; xyz, csv, summary)
end

_cfg_get(tbl, key, default) = haskey(tbl, key) ? tbl[key] : default

function _rebuild_config(
    cfg::SimulationConfig{T};
    pairpotentials::PairPotentialSet{T} = cfg.pairpotentials,
    max_events::Int = cfg.max_events,
) where {T}
    SimulationConfig(
        species = cfg.species,
        network = cfg.network,
        pairpotentials = pairpotentials,
        deposition = cfg.deposition,
        temperature_K = cfg.temperature_K,
        gas_temperature_K = cfg.gas_temperature_K,
        boundary = cfg.boundary,
        binding_mode = cfg.binding_mode,
        site_density_cm2 = cfg.site_density_cm2,
        optimize_tol_A = cfg.optimize_tol_A,
        optimize_maxiter = cfg.optimize_maxiter,
        record = cfg.record,
        end_time_s = cfg.end_time_s,
        max_events = max_events,
        stop_after_successful_adsorptions = cfg.stop_after_successful_adsorptions,
        stop_depletion_fraction = cfg.stop_depletion_fraction,
        relaxation = cfg.relaxation,
        record_density = cfg.record_density,
        record_porosity = cfg.record_porosity,
    )
end

function _parse_pair_key(key::AbstractString)
    parts = split(key, '-')
    length(parts) == 2 || error("Expected pair key of the form SpeciesA-SpeciesB, got '$key'")
    canonical_pair(Symbol(parts[1]), Symbol(parts[2]))
end

function _apply_lj_overrides(cfg::SimulationConfig{T}, lj_cfg::Dict{String,Any}) where {T}
    isempty(lj_cfg) && return cfg
    pair = cfg.pairpotentials
    sigma_A = T(_cfg_get(lj_cfg, "sigma_A", pair.sigma_A))
    cutoff_factor = T(_cfg_get(lj_cfg, "cutoff_factor", pair.cutoff_A / pair.sigma_A))
    contiguous_factor = T(_cfg_get(lj_cfg, "contiguous_factor", pair.contiguous_A / pair.sigma_A))
    bond_min_A = T(_cfg_get(lj_cfg, "bond_min_A", pair.bond_min_A))
    bond_max_A = T(_cfg_get(lj_cfg, "bond_max_A", pair.bond_max_A))
    explicit = copy(pair.explicit)
    if haskey(lj_cfg, "epsilon_K")
        for (key, value) in lj_cfg["epsilon_K"]
            explicit[_parse_pair_key(key)] = T(value)
        end
    end
    newpair = PairPotentialSet(
        explicit,
        sigma_A,
        sigma_A * cutoff_factor,
        sigma_A * contiguous_factor,
        bond_min_A,
        bond_max_A,
        pair.fallback,
        pair.reference_species,
        _cfg_get(lj_cfg, "source", pair.source),
    )
    _rebuild_config(cfg; pairpotentials = newpair)
end

function _override_run_settings!(sim::Simulation, cfg::Dict{String,Any})
    run_cfg = _cfg_get(cfg, "run", Dict{String,Any}())
    if haskey(run_cfg, "max_events")
        sim.config = _rebuild_config(sim.config; max_events = Int(run_cfg["max_events"]))
    end
    nothing
end

const _VALID_SCENARIOS = Set([:garrod2013, :clements2018, :christianson2021])
const _VALID_GRAIN_SIZES = Set([:small, :medium, :large])
const _VALID_ANGLE_MODES = Set([:background, :fixed])

function _validate_toml(cfg::Dict{String,Any}, path::AbstractString)
    scenario = Symbol(get(cfg, "scenario", "garrod2013"))
    scenario in _VALID_SCENARIOS || error("Unknown scenario '$(scenario)' in $path. Must be one of: $(join(_VALID_SCENARIOS, ", "))")
    physics = get(cfg, "physics", Dict{String,Any}())
    if haskey(physics, "temperature_K")
        physics["temperature_K"] > 0 || error("temperature_K must be positive in $path")
    end
    if haskey(physics, "gas_density_cm3")
        physics["gas_density_cm3"] > 0 || error("gas_density_cm3 must be positive in $path")
    end
    if haskey(physics, "angle_mode")
        Symbol(physics["angle_mode"]) in _VALID_ANGLE_MODES || error("angle_mode must be 'background' or 'fixed' in $path")
    end
    grain = get(cfg, "grain", Dict{String,Any}())
    if haskey(grain, "size")
        Symbol(grain["size"]) in _VALID_GRAIN_SIZES || error("grain.size must be 'small', 'medium', or 'large' in $path")
    end
    relaxation = get(cfg, "relaxation", Dict{String,Any}())
    for key in ("alpha", "beta")
        if haskey(relaxation, key)
            val = relaxation[key]
            0 <= val <= 1 || error("relaxation.$key must be between 0 and 1 in $path, got $val")
        end
    end
end

"""
    load_simulation_from_toml(path)

Create a configured simulation from a TOML input file. This provides a
file-based workflow on top of the preset constructors so users can
launch paper-style runs without editing Julia source.
"""
function load_simulation_from_toml(path::AbstractString)
    cfg = TOML.parsefile(path)
    _validate_toml(cfg, path)
    scenario = Symbol(_cfg_get(cfg, "scenario", "garrod2013"))
    seed = Int(_cfg_get(cfg, "seed", 1))
    physics = _cfg_get(cfg, "physics", Dict{String,Any}())
    grain = _cfg_get(cfg, "grain", Dict{String,Any}())
    run_cfg = _cfg_get(cfg, "run", Dict{String,Any}())
    relaxation = _cfg_get(cfg, "relaxation", Dict{String,Any}())

    sim = if scenario == :garrod2013
        garrod2013_setup(
            gas_density_cm3 = Float64(_cfg_get(physics, "gas_density_cm3", 2.0e4)),
            temperature_K = Float64(_cfg_get(physics, "temperature_K", 10.0)),
            grain_radius_atoms = Int(_cfg_get(grain, "radius_atoms", 5)),
            end_time_yr = Float64(_cfg_get(run_cfg, "end_time_yr", 1.0e3)),
            output_points = Int(_cfg_get(run_cfg, "output_points", 50)),
            random_seed = seed,
        )
    elseif scenario == :clements2018
        clements2018_setup(
            surface_size = (
                Int(_cfg_get(grain, "surface_nx", 80)),
                Int(_cfg_get(grain, "surface_ny", 80)),
            ),
            monolayers = Int(_cfg_get(grain, "monolayers", 25)),
            temperature_K = Float64(_cfg_get(physics, "temperature_K", 10.0)),
            deposition_rate_cm2_s = Float64(_cfg_get(physics, "deposition_rate_cm2_s", 1.0e13)),
            angle_mode = Symbol(_cfg_get(physics, "angle_mode", "background")),
            incidence_angle_deg = Float64(_cfg_get(physics, "incidence_angle_deg", 60.0)),
            alpha = Float64(_cfg_get(relaxation, "alpha", 0.7)),
            beta = Float64(_cfg_get(relaxation, "beta", 0.75)),
            output_points = Int(_cfg_get(run_cfg, "output_points", 50)),
            random_seed = seed,
        )
    elseif scenario == :christianson2021
        christianson2021_setup(
            porous = Bool(_cfg_get(grain, "porous", false)),
            size = Symbol(_cfg_get(grain, "size", "large")),
            temperature_K = Float64(_cfg_get(physics, "temperature_K", 10.0)),
            gas_density_cm3 = Float64(_cfg_get(physics, "gas_density_cm3", 2.0e4)),
            output_intervals = Int(_cfg_get(run_cfg, "output_intervals", 100)),
            random_seed = seed,
        )
    else
        error("Unknown scenario '$scenario' in $path")
    end

    sim.config = _apply_lj_overrides(sim.config, _cfg_get(cfg, "lennard_jones", Dict{String,Any}()))
    _override_run_settings!(sim, cfg)
    sim
end

"""
    run_from_toml(path; write_outputs = true)

Load a simulation from a TOML file, run it to completion, and optionally
write the standard output bundle described by the `[output]` section of
the same TOML file.
"""
function run_from_toml(path::AbstractString; write_outputs::Bool = true, log_every::Int = 0)
    cfg = TOML.parsefile(path)
    sim = load_simulation_from_toml(path)
    run!(sim; log_every = log_every)
    if write_outputs
        output_cfg = _cfg_get(cfg, "output", Dict{String,Any}())
        outdir = _cfg_get(output_cfg, "directory", joinpath(dirname(path), "outputs"))
        prefix = _cfg_get(output_cfg, "prefix", splitext(basename(path))[1])
        include_fixed_xyz = Bool(_cfg_get(output_cfg, "include_fixed_xyz", true))
        save_run_outputs(outdir, sim; prefix = prefix, include_fixed_xyz = include_fixed_xyz)
    end
    sim
end
