"""
    garrod2013_setup(; kwargs...)

Construct the small spherical-grain water-chemistry setup described by
Garrod (2013a).
"""
function garrod2013_setup(;
    gas_density_cm3::Float64 = 2.0e4,
    temperature_K::Float64 = 10.0,
    grain_radius_atoms::Int = 5,
    end_time_yr::Float64 = 1.0e3,
    random_seed::Int = 1,
    output_points::Int = 50,
)
    species = load_species_database()
    config = SimulationConfig(
        species = species,
        network = water_system_network(),
        pairpotentials = garrod2013_pairpotentials(),
        deposition = SphericalDeposition([:H, :O], 3.2),
        temperature_K = temperature_K,
        gas_temperature_K = temperature_K,
        boundary = NoBoundary(),
        binding_mode = :bond_window_sum_epsilon,
        record = OutputSchedule(times_s = collect(range(0.0, end_time_yr * YEAR_S; length = output_points))),
        end_time_s = end_time_yr * YEAR_S,
        max_events = 200_000,
        record_density = false,
        record_porosity = true,
    )
    gas = constant_gas_reservoir(Dict(:H => 2.0e-4 * gas_density_cm3, :O => 2.0e-4 * gas_density_cm3))
    particles = build_simple_cubic_grain(radius_atoms = grain_radius_atoms, sigma_A = 3.2, species = :Grain)
    initialize_simulation(config, particles, gas; seed = random_seed)
end

"""
    clements2018_setup(; kwargs...)

Construct the periodic water-deposition setup described by Clements et
al. (2018), including the optional non-thermal relaxation model.
"""
function clements2018_setup(;
    surface_size::Tuple{Int,Int} = (80, 80),
    monolayers::Int = 25,
    temperature_K::Float64 = 10.0,
    deposition_rate_cm2_s::Float64 = 1.0e13,
    angle_mode::Symbol = :background,
    incidence_angle_deg::Float64 = 60.0,
    alpha::Float64 = 0.7,
    beta::Float64 = 0.75,
    random_seed::Int = 2,
    output_points::Int = 50,
)
    species = load_species_database()
    sigma_A = 3.546
    nx, ny = surface_size
    boundary = PeriodicXYBoundary(nx * sigma_A, ny * sigma_A)
    target = nx * ny * monolayers
    config = SimulationConfig(
        species = species,
        network = ReactionNetwork(Reaction{Float64}[], Dict{Tuple{Symbol,Symbol},Vector{Int}}()),
        pairpotentials = clements2018_pairpotentials(),
        deposition = PlanarDeposition(:H2O, deposition_rate_cm2_s, 12 * sigma_A, angle_mode, deg2rad(incidence_angle_deg), 0.0),
        temperature_K = temperature_K,
        gas_temperature_K = 300.0,
        boundary = boundary,
        binding_mode = :cutoff_potential,
        record = OutputSchedule(every_n_events = max(1, target ÷ output_points)),
        max_events = 2 * target,
        stop_after_successful_adsorptions = Dict(:H2O => target),
        relaxation = RelaxationModel(alpha, beta),
        record_density = true,
        record_porosity = true,
    )
    gas = constant_gas_reservoir(Dict{Symbol,Float64}())
    particles = build_bcc_substrate(nx = nx, ny = ny, sigma_A = sigma_A, species = :Surface)
    initialize_simulation(config, particles, gas; seed = random_seed)
end

"""
    christianson2021_setup(; kwargs...)

Construct the porous or non-porous dark-cloud grain-chemistry setup
described by Christianson and Garrod (2021).
"""
function christianson2021_setup(;
    porous::Bool = false,
    size::Symbol = :large,
    temperature_K::Float64 = 10.0,
    gas_density_cm3::Float64 = 2.0e4,
    random_seed::Int = 3,
    output_intervals::Int = 100,
)
    species = load_species_database()
    radii = Dict(:small => 50.0, :medium => 75.0, :large => 100.0)
    outer_radius = radii[size]
    gas_to_dust_large = 10^10
    gas_to_dust = size == :large ? gas_to_dust_large : round(Int, gas_to_dust_large * (outer_radius / 100.0)^3)
    abundances = Dict(
        :H2 => 0.4999,
        :H => 2.0e-4,
        :O => 2.7e-4,
        :C => 9.0e-5,
        :N => 7.5e-5,
        :CO => 5.0e-5,
    )
    config = SimulationConfig(
        species = species,
        network = christianson2021_network(),
        pairpotentials = christianson2021_pairpotentials(),
        deposition = SphericalDeposition([:H, :O, :C, :N, :CO], 3.2),
        temperature_K = temperature_K,
        gas_temperature_K = temperature_K,
        boundary = NoBoundary(),
        binding_mode = :cutoff_potential,
        record = OutputSchedule(depletion_fractions = collect(range(0.0, 0.5; length = output_intervals))),
        max_events = 1_000_000,
        stop_depletion_fraction = 0.5,
        record_density = false,
        record_porosity = true,
    )
    gas = dynamic_gas_reservoir(
        abundances,
        gas_to_dust,
        gas_density_cm3;
        fixed_species = [:H],
        excluded_adsorption = [:H2],
        tracked_depletion = [:O, :C, :N, :CO],
    )
    particles = if porous
        core_radius = size == :large ? 50.0 : 25.0
        build_porous_grain(core_radius_A = core_radius, outer_radius_A = outer_radius, sigma_A = 3.2, species = :GrainCarbon, seed = random_seed)
    else
        build_amorphous_shell(outer_radius_A = outer_radius, sigma_A = 3.2, species = :GrainCarbon)
    end
    initialize_simulation(config, particles, gas; seed = random_seed)
end
