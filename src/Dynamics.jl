function constant_gas_reservoir(number_densities_cm3::Dict{Symbol,Float64}; excluded_adsorption = Symbol[], fixed_species = Symbol[], sticking = Dict{Symbol,Float64}(), tracked_depletion = Symbol[])
    GasReservoir(
        copy(number_densities_cm3),
        Dict{Symbol,Int}(),
        Dict{Symbol,Int}(),
        nothing,
        Set(fixed_species),
        Set(excluded_adsorption),
        copy(sticking),
        Set(tracked_depletion),
    )
end

function dynamic_gas_reservoir(
    abundances::Dict{Symbol,Float64},
    total_hydrogen_count::Int,
    nH_cm3::Float64;
    fixed_species = Symbol[],
    excluded_adsorption = Symbol[],
    sticking = Dict{Symbol,Float64}(),
    tracked_depletion = Symbol[],
)
    volume_cm3 = total_hydrogen_count / nH_cm3
    counts = Dict{Symbol,Int}()
    densities = Dict{Symbol,Float64}()
    for (species, abundance) in abundances
        counts[species] = round(Int, abundance * total_hydrogen_count)
        densities[species] = counts[species] / volume_cm3
    end
    GasReservoir(
        densities,
        copy(counts),
        copy(counts),
        volume_cm3,
        Set(fixed_species),
        Set(excluded_adsorption),
        copy(sticking),
        Set(tracked_depletion),
    )
end

function _update_density!(gas::GasReservoir, species::Symbol)
    gas.representative_volume_cm3 === nothing && return
    species in gas.fixed_species && return
    gas.number_densities_cm3[species] = get(gas.remaining_counts, species, 0) / gas.representative_volume_cm3
end

function _consume_gas!(gas::GasReservoir, species::Symbol)
    haskey(gas.remaining_counts, species) || return
    species in gas.fixed_species && return
    gas.remaining_counts[species] = max(0, gas.remaining_counts[species] - 1)
    _update_density!(gas, species)
end

function _return_to_gas!(gas::GasReservoir, species::Symbol)
    haskey(gas.remaining_counts, species) || return
    species in gas.fixed_species && return
    gas.remaining_counts[species] = gas.remaining_counts[species] + 1
    _update_density!(gas, species)
end

"""
    initialize_simulation(config, particles, gas; seed = 1)

Create a `Simulation` from a configuration, an initial particle list,
and a gas reservoir. The constructor records an initial snapshot at
`t = 0` so file-based outputs always contain the starting state.
"""
function initialize_simulation(config::SimulationConfig{T}, particles::Vector{Particle{T}}, gas::GasReservoir{T}; seed::Int = 1) where {T}
    state = SimulationState(
        copy(particles),
        gas,
        zero(T),
        0,
        isempty(particles) ? 1 : maximum(p.id for p in particles) + 1,
        MersenneTwister(seed),
        Snapshot{T}[],
        1,
        1,
        Dict{Symbol,Int}(),
    )
    sim = Simulation(config, state)
    record_snapshot!(sim)
    sim
end

function _thermal_velocity_cm_s(sim::Simulation, species::Symbol)
    m = sim.config.species[species].mass_amu * AMU_G
    sqrt(8 * KB_ERG * sim.config.gas_temperature_K / (π * m))
end

function _bounding_sphere_radius_A(sim::Simulation)
    maximum(norm(p.position) + p.radius_A for p in sim.state.particles) + sim.config.pairpotentials.sigma_A
end

function _adsorption_events(sim::Simulation)
    cfg = sim.config
    gas = sim.state.gas
    events = Event{Float64}[]
    if cfg.deposition isa SphericalDeposition
        radius_cm = _bounding_sphere_radius_A(sim) * ANGSTROM_CM
        cross_section_cm2 = π * radius_cm^2
        for species in cfg.deposition.gas_species
            species in gas.excluded_adsorption && continue
            density = get(gas.number_densities_cm3, species, 0.0)
            density <= 0 && continue
            sticking = get(gas.sticking_coefficients, species, 1.0)
            rate = cross_section_cm2 * _thermal_velocity_cm_s(sim, species) * density * sticking
            push!(events, Event(Adsorption, rate, 0, 0, nothing, species, 0))
        end
    elseif cfg.deposition isa PlanarDeposition
        dep = cfg.deposition
        boundary = cfg.boundary::PeriodicXYBoundary
        area_cm2 = boundary.lx_A * boundary.ly_A * ANGSTROM_CM^2
        rate = dep.flux_cm2_s * area_cm2
        push!(events, Event(Adsorption, rate, 0, 0, nothing, dep.species, 0))
    end
    events
end

function _reaction_candidates(sim::Simulation; barrierless_only::Bool = false, cell_list = nothing)
    cfg = sim.config
    particles = sim.state.particles
    cl = something(cell_list, build_cell_list(particles, cfg.pairpotentials.cutoff_A, cfg.boundary))
    events = Event{Float64}[]
    visited = Set{Tuple{Int,Int}}()
    for i in eachindex(particles)
        particles[i].fixed && continue
        for j in contiguous_partners(particles, cl, cfg.boundary, cfg.pairpotentials, i)
            key = i < j ? (i, j) : (j, i)
            key in visited && continue
            push!(visited, key)
            reaction_ids = get(cfg.network.index, canonical_pair(particles[i].species, particles[j].species), Int[])
            for reaction_id in reaction_ids
                reaction = cfg.network.reactions[reaction_id]
                if barrierless_only && reaction.activation_barrier_K > 0
                    continue
                elseif !barrierless_only && reaction.activation_barrier_K <= 0
                    continue
                end
                e1 = max(desorption_energy_K(sim, i; cell_list = cl), 1.0)
                e2 = max(desorption_energy_K(sim, j; cell_list = cl), 1.0)
                ν = vibrational_frequency_s(sim, particles[i].species, e1) + vibrational_frequency_s(sim, particles[j].species, e2)
                rate = ν * reaction_probability(sim, reaction)
                push!(events, Event(ReactionEvent, rate, i, j, nothing, nothing, reaction_id))
            end
        end
    end
    events
end

function _diffusion_and_desorption_events(sim::Simulation; cell_list = nothing)
    cfg = sim.config
    cell_list = something(cell_list, build_cell_list(sim.state.particles, cfg.pairpotentials.cutoff_A, cfg.boundary))
    events = Event{Float64}[]
    for idx in eachindex(sim.state.particles)
        particle = sim.state.particles[idx]
        particle.fixed && continue
        paths = diffusion_paths(sim, idx; cell_list = cell_list)
        isempty(paths) && continue
        edes = desorption_energy_K(sim, idx; cell_list = cell_list)
        ν = vibrational_frequency_s(sim, particle.species, edes)
        push!(events, Event(Desorption, ν * exp(-edes / cfg.temperature_K), idx, 0, nothing, nothing, 0))
        npaths = length(paths)
        for path in paths
            rate = ν * exp(-path.barrier_K / cfg.temperature_K) / npaths
            push!(events, Event(Diffusion, rate, idx, 0, path, nothing, 0))
        end
    end
    events
end

function enumerate_events(sim::Simulation)
    cell_list = build_cell_list(sim.state.particles, sim.config.pairpotentials.cutoff_A, sim.config.boundary)
    vcat(
        _adsorption_events(sim),
        _diffusion_and_desorption_events(sim; cell_list = cell_list),
        _reaction_candidates(sim; cell_list = cell_list),
    )
end

function _sample_event(rng::AbstractRNG, events::Vector{Event{T}}) where {T}
    total_rate = sum(event.rate_s for event in events)
    total_rate <= 0 && return nothing, zero(T)
    threshold = rand(rng) * total_rate
    cumulative = zero(T)
    for event in events
        cumulative += event.rate_s
        if cumulative >= threshold
            return event, total_rate
        end
    end
    events[end], total_rate
end

function _choose_barrierless_reaction!(sim::Simulation)
    events = _reaction_candidates(sim; barrierless_only = true)
    isempty(events) && return false
    event, _ = _sample_event(sim.state.rng, events)
    _execute_reaction!(sim, event; moved_particle = nothing)
    true
end

function _insert_particle!(sim::Simulation, species::Symbol, position::SVector{3,Float64}; fixed::Bool = false)
    particle = Particle(sim.state.next_particle_id, species, position, sim.config.species[species].radius_A, fixed)
    push!(sim.state.particles, particle)
    sim.state.next_particle_id += 1
    length(sim.state.particles)
end

function _remove_particles!(sim::Simulation, indices::Vararg{Int})
    for idx in sort(collect(indices), rev = true)
        deleteat!(sim.state.particles, idx)
    end
end

function _single_product_position(sim::Simulation, i::Int, j::Int; moved_particle::Union{Nothing,Int})
    p1 = sim.state.particles[i].position
    p2 = sim.state.particles[j].position
    if moved_particle === i
        return p2
    elseif moved_particle === j
        return p1
    end
    wrap_position((p1 + p2) / 2, sim.config.boundary)
end

function _execute_reaction!(sim::Simulation, event::Event; moved_particle::Union{Nothing,Int})
    i, j = event.particle, event.partner
    reaction = sim.config.network.reactions[event.reaction_index]
    p1 = sim.state.particles[i]
    p2 = sim.state.particles[j]
    sep = displacement(p1.position, p2.position, sim.config.boundary)
    unit = norm(sep) == 0 ? SVector(1.0, 0.0, 0.0) : sep / norm(sep)
    products = reaction.products
    particles = sim.state.particles
    cell_list = build_cell_list(particles, sim.config.pairpotentials.cutoff_A, sim.config.boundary)
    positions = SVector{3,Float64}[]
    species = Symbol[]
    if products[1] !== nothing && products[2] === nothing
        pos = _single_product_position(sim, i, j; moved_particle = moved_particle)
        optimized = optimize_position(
            particles,
            cell_list,
            sim.config.boundary,
            sim.config.pairpotentials,
            products[1]::Symbol,
            pos;
            tol_A = sim.config.optimize_tol_A,
            maxiter = sim.config.optimize_maxiter,
        )
        push!(positions, optimized)
        push!(species, products[1]::Symbol)
    elseif products[1] !== nothing && products[2] !== nothing
        pos1 = wrap_position(p1.position - 0.25 * sim.config.pairpotentials.sigma_A * unit, sim.config.boundary)
        pos2 = wrap_position(p2.position + 0.25 * sim.config.pairpotentials.sigma_A * unit, sim.config.boundary)
        opt1 = optimize_position(
            particles,
            cell_list,
            sim.config.boundary,
            sim.config.pairpotentials,
            products[1]::Symbol,
            pos1;
            tol_A = sim.config.optimize_tol_A,
            maxiter = sim.config.optimize_maxiter,
        )
        opt2 = optimize_position(
            particles,
            cell_list,
            sim.config.boundary,
            sim.config.pairpotentials,
            products[2]::Symbol,
            pos2;
            tol_A = sim.config.optimize_tol_A,
            maxiter = sim.config.optimize_maxiter,
        )
        append!(positions, (opt1, opt2))
        append!(species, (products[1]::Symbol, products[2]::Symbol))
    end
    _remove_particles!(sim, i, j)
    for (sp, pos) in zip(species, positions)
        _insert_particle!(sim, sp, pos)
    end
end

function _attempt_spherical_adsorption!(sim::Simulation, species::Symbol)
    cfg = sim.config
    cell_list = build_cell_list(sim.state.particles, cfg.pairpotentials.cutoff_A, cfg.boundary)
    radius = _bounding_sphere_radius_A(sim) + (cfg.deposition::SphericalDeposition).bounding_margin_A
    start = sample_unit_vector(sim.state.rng) * radius
    direction = sample_unit_vector(sim.state.rng)
    dot(direction, start) > 0 && (direction = -direction)
    contact = trace_to_contact(
        sim.state.particles,
        cell_list,
        cfg.boundary,
        start,
        direction,
        cfg.pairpotentials.sigma_A;
            max_distance_A = 2 * radius,
            step_A = 0.2 * cfg.pairpotentials.sigma_A,
    )
    contact === nothing && return false
    _, position = contact
    optimized = optimize_position(
        sim.state.particles,
        cell_list,
        cfg.boundary,
        cfg.pairpotentials,
        species,
        position;
        tol_A = cfg.optimize_tol_A,
        maxiter = cfg.optimize_maxiter,
    )
    _insert_particle!(sim, species, optimized)
    sim.state.deposition_successes[species] = get(sim.state.deposition_successes, species, 0) + 1
    _consume_gas!(sim.state.gas, species)
    true
end

function _attempt_planar_adsorption!(sim::Simulation, species::Symbol)
    cfg = sim.config
    dep = cfg.deposition::PlanarDeposition
    boundary = cfg.boundary::PeriodicXYBoundary
    cell_list = build_cell_list(sim.state.particles, cfg.pairpotentials.cutoff_A, cfg.boundary)
    x = rand(sim.state.rng) * boundary.lx_A
    y = rand(sim.state.rng) * boundary.ly_A
    z = maximum(p.position[3] for p in sim.state.particles) + dep.start_height_A
    start = SVector(x, y, z)
    direction = dep.angle_mode == :background ? sample_background_direction(sim.state.rng) : sample_fixed_direction(dep.incidence_theta_rad, dep.azimuth_rad)
    contact = trace_to_contact(
        sim.state.particles,
        cell_list,
        cfg.boundary,
        start,
        direction,
        cfg.pairpotentials.sigma_A;
        max_distance_A = dep.start_height_A + 10 * cfg.pairpotentials.sigma_A + abs(z - minimum(p.position[3] for p in sim.state.particles)),
        step_A = 0.2 * cfg.pairpotentials.sigma_A,
    )
    contact === nothing && return false
    _, position = contact
    optimized = optimize_position(
        sim.state.particles,
        cell_list,
        cfg.boundary,
        cfg.pairpotentials,
        species,
        position;
        tol_A = cfg.optimize_tol_A,
        maxiter = cfg.optimize_maxiter,
    )
    idx = _insert_particle!(sim, species, optimized)
    sim.state.deposition_successes[species] = get(sim.state.deposition_successes, species, 0) + 1
    if sim.config.relaxation !== nothing
        _apply_relaxation!(sim, idx)
    end
    true
end

function _find_particle_by_id(sim::Simulation, id::Int)
    for idx in eachindex(sim.state.particles)
        sim.state.particles[idx].id == id && return idx
    end
    return nothing
end

function _apply_relaxation!(sim::Simulation, particle_index::Int)
    model = sim.config.relaxation
    model === nothing && return
    particle_id = sim.state.particles[particle_index].id
    species = sim.state.particles[particle_index].species
    kinetic_init = randexp(sim.state.rng) * sim.config.gas_temperature_K
    potential_init = desorption_energy_K(sim, particle_index)
    available = model.alpha * (kinetic_init + potential_init)
    while true
        idx = _find_particle_by_id(sim, particle_id)
        idx === nothing && return  # particle was consumed by a reaction
        sim.state.particles[idx].species == species || return  # species changed
        paths = diffusion_paths(sim, idx)
        accessible = [path for path in paths if path.barrier_K <= available]
        isempty(accessible) && break
        chosen = accessible[rand(sim.state.rng, 1:length(accessible))]
        old_potential = desorption_energy_K(sim, idx)
        sim.state.particles[idx].position = diffuse_position(sim, idx, chosen)
        # Re-lookup index: diffuse_position doesn't remove particles, but be safe
        idx = _find_particle_by_id(sim, particle_id)
        idx === nothing && return
        new_potential = desorption_energy_K(sim, idx)
        deltaE = new_potential - (old_potential - chosen.barrier_K)
        available = (available - chosen.barrier_K + deltaE) * model.beta
        available > 0 || break
        # Immediate barrierless chemistry can consume the relaxed particle.
        while _choose_barrierless_reaction!(sim)
        end
    end
end

function _attempt_desorption!(sim::Simulation, index::Int)
    cfg = sim.config
    particles = sim.state.particles
    cell_list = build_cell_list(particles, cfg.pairpotentials.cutoff_A, cfg.boundary)
    particle = particles[index]
    contiguous = contiguous_partners(particles, cell_list, cfg.boundary, cfg.pairpotentials, index)
    isempty(contiguous) && return false
    outward = zeros(SVector{3,Float64})
    for partner_idx in contiguous
        outward += particle.position - particles[partner_idx].position
    end
    norm(outward) == 0 && return false
    direction = outward / norm(outward)
    max_distance_A = cfg.boundary isa PeriodicXYBoundary ? 10 * cfg.pairpotentials.sigma_A + maximum(p.position[3] for p in particles) - minimum(p.position[3] for p in particles) : 2 * (_bounding_sphere_radius_A(sim) + cfg.pairpotentials.sigma_A)
    contact = trace_to_contact(
        particles,
        cell_list,
        cfg.boundary,
        particle.position + direction * (0.2 * cfg.pairpotentials.sigma_A),
        direction,
        cfg.pairpotentials.sigma_A;
        max_distance_A = max_distance_A,
        step_A = 0.2 * cfg.pairpotentials.sigma_A,
        ignore_indices = (index,),
    )
    species = particle.species
    if contact === nothing
        _remove_particles!(sim, index)
        _return_to_gas!(sim.state.gas, species)
        return true
    end
    _, position = contact
    optimized = optimize_position(
        particles,
        cell_list,
        cfg.boundary,
        cfg.pairpotentials,
        species,
        position;
        tol_A = cfg.optimize_tol_A,
        maxiter = cfg.optimize_maxiter,
        ignore_indices = (index,),
    )
    sim.state.particles[index].position = optimized
    false
end

function _execute_event!(sim::Simulation, event::Event)
    if event.kind == Adsorption
        success = sim.config.deposition isa SphericalDeposition ? _attempt_spherical_adsorption!(sim, event.species::Symbol) : _attempt_planar_adsorption!(sim, event.species::Symbol)
        success || return
    elseif event.kind == Diffusion
        event.particle <= length(sim.state.particles) || return
        sim.state.particles[event.particle].position = diffuse_position(sim, event.particle, event.path::DiffusionPath{Float64})
    elseif event.kind == Desorption
        event.particle <= length(sim.state.particles) || return
        _attempt_desorption!(sim, event.particle)
    elseif event.kind == ReactionEvent
        event.particle <= length(sim.state.particles) || return
        event.partner <= length(sim.state.particles) || return
        _execute_reaction!(sim, event; moved_particle = nothing)
    end
    while _choose_barrierless_reaction!(sim)
    end
end

function _should_record(sim::Simulation)
    sched = sim.config.record
    st = sim.state
    if sched.every_n_events > 0 && st.event_index % sched.every_n_events == 0
        return true
    end
    if st.next_time_index <= length(sched.times_s) && st.time_s >= sched.times_s[st.next_time_index]
        st.next_time_index += 1
        return true
    end
    depletion = _depletion_fraction(st.gas)
    if st.next_depletion_index <= length(sched.depletion_fractions) && depletion >= sched.depletion_fractions[st.next_depletion_index]
        st.next_depletion_index += 1
        return true
    end
    false
end

function _stop_condition(sim::Simulation)
    sim.state.time_s >= sim.config.end_time_s && return true
    sim.state.event_index >= sim.config.max_events && return true
    for (species, target) in sim.config.stop_after_successful_adsorptions
        get(sim.state.deposition_successes, species, 0) >= target || continue
        return true
    end
    _depletion_fraction(sim.state.gas) >= sim.config.stop_depletion_fraction && return true
    false
end

"""
    step!(sim)

Advance the kinetic Monte Carlo trajectory by one Gillespie event.
Returns `true` when an event was executed and `false` when no events
remain.
"""
function step!(sim::Simulation)
    events = enumerate_events(sim)
    isempty(events) && return false
    event, total_rate = _sample_event(sim.state.rng, events)
    event === nothing && return false
    sim.state.time_s += -log(rand(sim.state.rng)) / total_rate
    sim.state.event_index += 1
    _execute_event!(sim, event)
    _should_record(sim) && record_snapshot!(sim)
    true
end

"""
    run!(sim; log_every = 0)

Run a simulation until one of its configured stopping conditions is met.
Set `log_every` to a positive integer to print a progress line every N
events.
"""
function run!(sim::Simulation; log_every::Int = 0)
    while !_stop_condition(sim)
        step!(sim) || break
        if log_every > 0 && sim.state.event_index % log_every == 0
            @printf("[MIMICK] event %d  t = %.4e s  particles = %d\n",
                sim.state.event_index, sim.state.time_s, count(p -> !p.fixed, sim.state.particles))
        end
    end
    sim
end
