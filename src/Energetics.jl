function _explicit_epsilon_K(explicit::Dict{Tuple{Symbol,Symbol},T}, species_a::Symbol, species_b::Symbol) where {T}
    key = canonical_pair(species_a, species_b)
    haskey(explicit, key) || error("No explicit pairwise epsilon for $(species_a)-$(species_b)")
    explicit[key]
end

function pair_epsilon_K(pairpotentials::PairPotentialSet{T}, species_a::Symbol, species_b::Symbol) where {T}
    key = canonical_pair(species_a, species_b)
    if haskey(pairpotentials.explicit, key)
        return pairpotentials.explicit[key]
    end
    if pairpotentials.fallback == :min_reference
        pairpotentials.reference_species === nothing && error("reference species required for min-reference fallback")
        ref = pairpotentials.reference_species
        ea = _explicit_epsilon_K(pairpotentials.explicit, species_a, ref)
        eb = _explicit_epsilon_K(pairpotentials.explicit, species_b, ref)
        return min(ea, eb)
    end
    error("No pairwise epsilon defined for $(species_a)-$(species_b)")
end

function pair_potential_K(epsilon_K::T, sigma_A::T, cutoff_A::T, r_A::T) where {T}
    (r_A >= cutoff_A || r_A <= zero(T)) && return zero(T)
    invsr = sigma_A / r_A
    raw = invsr^12 - 2 * invsr^6
    invsrc = sigma_A / cutoff_A
    rawc = invsrc^12 - 2 * invsrc^6
    scale = 1 / (one(T) - rawc)
    epsilon_K * (raw - rawc) * scale
end

function pair_potential_K(pairpotentials::PairPotentialSet{T}, species_a::Symbol, species_b::Symbol, r_A::T) where {T}
    epsilon = pair_epsilon_K(pairpotentials, species_a, species_b)
    pair_potential_K(epsilon, pairpotentials.sigma_A, pairpotentials.cutoff_A, r_A)
end

function pair_force_vector(
    pairpotentials::PairPotentialSet{T},
    species_a::Symbol,
    species_b::Symbol,
    displacement_ab::SVector{3,T},
) where {T}
    r_A = norm(displacement_ab)
    (r_A <= zero(T) || r_A >= pairpotentials.cutoff_A) && return zero(SVector{3,T})
    epsilon = pair_epsilon_K(pairpotentials, species_a, species_b)
    invsrc = pairpotentials.sigma_A / pairpotentials.cutoff_A
    rawc = invsrc^12 - 2 * invsrc^6
    scale = 1 / (one(T) - rawc)
    dVdr = epsilon * scale * (-12 * pairpotentials.sigma_A^12 / r_A^13 + 12 * pairpotentials.sigma_A^6 / r_A^7)
    -(dVdr / r_A) * displacement_ab
end

function local_potential_K(
    particles::Vector{Particle{T}},
    cell_list,
    boundary::AbstractBoundary,
    pairpotentials::PairPotentialSet{T},
    species::Symbol,
    position::SVector{3,T};
    ignore_indices::Tuple{Vararg{Int}} = (),
) where {T}
    ignore = Set(ignore_indices)
    energy = zero(T)
    for idx in nearby_indices(particles, cell_list, position, boundary)
        idx in ignore && continue
        r_A = distance(position, particles[idx].position, boundary)
        r_A >= pairpotentials.cutoff_A && continue
        energy += pair_potential_K(pairpotentials, species, particles[idx].species, r_A)
    end
    energy
end

function local_force_vector(
    particles::Vector{Particle{T}},
    cell_list,
    boundary::AbstractBoundary,
    pairpotentials::PairPotentialSet{T},
    species::Symbol,
    position::SVector{3,T};
    ignore_indices::Tuple{Vararg{Int}} = (),
) where {T}
    ignore = Set(ignore_indices)
    force = zero(SVector{3,T})
    for idx in nearby_indices(particles, cell_list, position, boundary)
        idx in ignore && continue
        Δ = displacement(position, particles[idx].position, boundary)
        norm(Δ) >= pairpotentials.cutoff_A && continue
        force += pair_force_vector(pairpotentials, species, particles[idx].species, Δ)
    end
    force
end

"""
    optimize_position(...)

Iterative local minimization used after adsorption and diffusion, as
described by Garrod (2013a) and Clements et al. (2018). The procedure
advances along the local force and backtracks if a trial step fails to
decrease the potential.
"""
function optimize_position(
    particles::Vector{Particle{T}},
    cell_list,
    boundary::AbstractBoundary,
    pairpotentials::PairPotentialSet{T},
    species::Symbol,
    initial_position::SVector{3,T};
    tol_A::T = T(5.0e-3),
    maxiter::Int = 200,
    ignore_indices::Tuple{Vararg{Int}} = (),
) where {T}
    pos = wrap_position(initial_position, boundary)
    energy = local_potential_K(particles, cell_list, boundary, pairpotentials, species, pos; ignore_indices = ignore_indices)
    step_A = T(0.25) * pairpotentials.sigma_A
    for _ in 1:maxiter
        force = local_force_vector(particles, cell_list, boundary, pairpotentials, species, pos; ignore_indices = ignore_indices)
        force_norm = norm(force)
        force_norm < tol_A && break
        direction = force / force_norm
        accepted = false
        local_step = step_A
        while local_step > tol_A / 10
            candidate = wrap_position(pos + local_step * direction, boundary)
            candidate_energy = local_potential_K(particles, cell_list, boundary, pairpotentials, species, candidate; ignore_indices = ignore_indices)
            if candidate_energy < energy
                pos = candidate
                energy = candidate_energy
                step_A = min(pairpotentials.sigma_A, local_step * 1.2)
                accepted = true
                break
            end
            local_step /= 2
        end
        accepted || break
    end
    pos
end

function neighbor_indices_within(
    particles::Vector{Particle{T}},
    cell_list,
    boundary::AbstractBoundary,
    index::Int,
    radius_A::T,
) where {T}
    center = particles[index].position
    result = Int[]
    for idx in nearby_indices(particles, cell_list, center, boundary)
        idx == index && continue
        distance(center, particles[idx].position, boundary) <= radius_A || continue
        push!(result, idx)
    end
    result
end

function contiguous_partners(particles, cell_list, boundary, pairpotentials, index)
    neighbor_indices_within(particles, cell_list, boundary, index, pairpotentials.contiguous_A)
end

function bonded_partners(particles, cell_list, boundary, pairpotentials, index)
    partners = Int[]
    origin = particles[index].position
    for idx in nearby_indices(particles, cell_list, origin, boundary)
        idx == index && continue
        r = distance(origin, particles[idx].position, boundary)
        pairpotentials.bond_min_A <= r <= pairpotentials.bond_max_A || continue
        push!(partners, idx)
    end
    partners
end

function desorption_energy_K(sim::Simulation, index::Int; cell_list = nothing)
    particles = sim.state.particles
    cfg = sim.config
    cell_list = something(cell_list, build_cell_list(particles, cfg.pairpotentials.cutoff_A, cfg.boundary))
    particle = particles[index]
    if cfg.binding_mode == :bond_window_sum_epsilon
        energy = zero(eltype((cfg.temperature_K,)))
        for idx in bonded_partners(particles, cell_list, cfg.boundary, cfg.pairpotentials, index)
            energy += pair_epsilon_K(cfg.pairpotentials, particle.species, particles[idx].species)
        end
        return energy
    end
    energy = zero(eltype((cfg.temperature_K,)))
    for idx in neighbor_indices_within(particles, cell_list, cfg.boundary, index, cfg.pairpotentials.cutoff_A)
        r = distance(particle.position, particles[idx].position, cfg.boundary)
        energy += -pair_potential_K(cfg.pairpotentials, particle.species, particles[idx].species, r)
    end
    energy
end

function vibrational_frequency_s(sim::Simulation, species::Symbol, desorption_energy_K::Real)
    desorption_energy_K <= 0 && return 0.0
    mass_g = sim.config.species[species].mass_amu * AMU_G
    sqrt(2 * sim.config.site_density_cm2 * desorption_energy_K * KB_ERG / (π^2 * mass_g))
end

function reaction_probability(sim::Simulation, reaction::Reaction{T}) where {T}
    reaction.activation_barrier_K <= 0 && return one(T)
    thermal = exp(-reaction.activation_barrier_K / sim.config.temperature_K)
    m1 = sim.config.species[reaction.reactants[1]].mass_amu * AMU_G
    m2 = sim.config.species[reaction.reactants[2]].mass_amu * AMU_G
    μ = m1 * m2 / (m1 + m2)
    width_cm = reaction.barrier_width_A * ANGSTROM_CM
    barrier_erg = reaction.activation_barrier_K * KB_ERG
    tunneling = exp(-2 * width_cm * sqrt(2 * μ * barrier_erg) / HBAR_ERG_S)
    max(thermal, tunneling)
end

function reaction_rate_s(sim::Simulation, reaction_index::Int, particle_i::Int, particle_j::Int)
    reaction = sim.config.network.reactions[reaction_index]
    e_i = max(desorption_energy_K(sim, particle_i), 1.0)
    e_j = max(desorption_energy_K(sim, particle_j), 1.0)
    ν = vibrational_frequency_s(sim, reaction.reactants[1], e_i)
    ν += vibrational_frequency_s(sim, reaction.reactants[2], e_j)
    ν * reaction_probability(sim, reaction)
end

function _path_plane_sign(origin, a, b, other)
    normal = cross(a - origin, b - origin)
    norm(normal) == 0 && return 0.0
    dot(normal, other - origin)
end

function _rotation_barrier_K(sim::Simulation, index::Int, saddle_pair::NTuple{2,Int}; cell_list = nothing)
    particles = sim.state.particles
    cfg = sim.config
    cell_list = something(cell_list, build_cell_list(particles, cfg.pairpotentials.cutoff_A, cfg.boundary))
    particle = particles[index]
    origin = particle.position
    j, k = saddle_pair
    axis_origin = (particles[j].position + particles[k].position) / 2
    axis = displacement(particles[j].position, particles[k].position, cfg.boundary)
    norm(axis) == 0 && return Inf
    axis /= norm(axis)

    if cfg.binding_mode == :bond_window_sum_epsilon
        partners = bonded_partners(particles, cell_list, cfg.boundary, cfg.pairpotentials, index)
        energy = zero(eltype((cfg.temperature_K,)))
        for idx in partners
            idx in saddle_pair && continue
            energy += pair_epsilon_K(cfg.pairpotentials, particle.species, particles[idx].species)
        end
        return energy
    end

    barrier = zero(eltype((cfg.temperature_K,)))
    current = origin
    partners = neighbor_indices_within(particles, cell_list, cfg.boundary, index, cfg.pairpotentials.cutoff_A)
    for partner_idx in partners
        partner_idx in saddle_pair && continue
        partner = particles[partner_idx]
        r0 = distance(current, partner.position, cfg.boundary)
        rmax = r0
        for frac in range(zero(eltype(origin)), eltype(origin)(π); length = 24)
            rotated = rotate_about_axis(current, axis_origin, axis, frac)
            r = distance(rotated, partner.position, cfg.boundary)
            rmax = max(rmax, r)
        end
        if rmax > r0
            v0 = pair_potential_K(cfg.pairpotentials, particle.species, partner.species, r0)
            v1 = pair_potential_K(cfg.pairpotentials, particle.species, partner.species, min(rmax, cfg.pairpotentials.cutoff_A))
            barrier += max(zero(barrier), v1 - v0)
        end
    end
    barrier
end

"""
    diffusion_paths(sim, index)

Determine the viable saddle-point diffusion routes for a particle using
the plane test of Garrod (2013a) and the stretched-bond barrier
treatment of the updated model described by Clements et al. (2018) and
Christianson & Garrod (2021).
"""
function diffusion_paths(sim::Simulation, index::Int; cell_list = nothing)
    particles = sim.state.particles
    cfg = sim.config
    cell_list = something(cell_list, build_cell_list(particles, cfg.pairpotentials.cutoff_A, cfg.boundary))
    contiguous = contiguous_partners(particles, cell_list, cfg.boundary, cfg.pairpotentials, index)
    length(contiguous) < 2 && return DiffusionPath{Float64}[]
    origin = particles[index].position
    paths = DiffusionPath{Float64}[]
    for a_idx in 1:length(contiguous)-1
        for b_idx in a_idx+1:length(contiguous)
            j = contiguous[a_idx]
            k = contiguous[b_idx]
            signs = Float64[]
            for other in contiguous
                other == j && continue
                other == k && continue
                s = _path_plane_sign(origin, particles[j].position, particles[k].position, particles[other].position)
                abs(s) < 1e-8 && continue
                push!(signs, sign(s))
            end
            isempty(signs) || length(unique(signs)) == 1 || continue
            allowed_sign = isempty(signs) ? 1 : Int(-first(signs))
            barrier = _rotation_barrier_K(sim, index, (j, k); cell_list = cell_list)
            isfinite(barrier) || continue
            push!(paths, DiffusionPath((j, k), barrier, allowed_sign))
        end
    end
    paths
end

function free_particle(sim::Simulation, index::Int; cell_list = nothing)
    !sim.state.particles[index].fixed && !isempty(diffusion_paths(sim, index; cell_list = cell_list))
end

function diffuse_position(sim::Simulation, index::Int, path::DiffusionPath{T}) where {T}
    particles = sim.state.particles
    cfg = sim.config
    particle = particles[index]
    j, k = path.saddle_pair
    pj = particles[j].position
    pk = particles[k].position
    axis_origin = (pj + pk) / 2
    axis = displacement(pj, pk, cfg.boundary)
    axis /= norm(axis)
    origin = particle.position
    best = origin
    collided = false
    cell_list = build_cell_list(particles, cfg.pairpotentials.cutoff_A, cfg.boundary)
    for angle in range(T(0.05), T(π), length = 60)
        candidate_pos = rotate_about_axis(origin, axis_origin, axis, T(path.allowed_sign) * angle)
        candidate_pos = wrap_position(candidate_pos, cfg.boundary)
        for idx in nearby_indices(particles, cell_list, candidate_pos, cfg.boundary)
            idx == index && continue
            if distance(candidate_pos, particles[idx].position, cfg.boundary) <= cfg.pairpotentials.contiguous_A
                best = candidate_pos
                collided = true
                break
            end
        end
        collided && break
        best = candidate_pos
    end
    optimize_position(
        particles,
        cell_list,
        cfg.boundary,
        cfg.pairpotentials,
        particle.species,
        best;
        tol_A = cfg.optimize_tol_A,
        maxiter = cfg.optimize_maxiter,
        ignore_indices = (index,),
    )
end
