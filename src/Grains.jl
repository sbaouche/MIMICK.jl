function _uniform_grain_pairpotentials(sigma_A::Real)
    PairPotentialSet(
        Dict(canonical_pair(:GrainCarbon, :GrainCarbon) => 100.0),
        float(sigma_A),
        float(2.5 * sigma_A),
        float(1.5 * sigma_A),
        0.0,
        float(2.5 * sigma_A),
        :explicit_only,
        nothing,
        "Builder-only uniform grain potentials",
    )
end

function _relax_fixed_atoms!(particles::Vector{Particle{Float64}}, sigma_A::Float64; sweeps::Int = 2)
    pairpotentials = _uniform_grain_pairpotentials(sigma_A)
    boundary = NoBoundary()
    for _ in 1:sweeps
        cell_list = build_cell_list(particles, pairpotentials.cutoff_A, boundary)
        order = randperm(length(particles))
        for idx in order
            particles[idx].position = optimize_position(
                particles,
                cell_list,
                boundary,
                pairpotentials,
                particles[idx].species,
                particles[idx].position;
                tol_A = 5e-3,
                maxiter = 100,
                ignore_indices = (idx,),
            )
        end
    end
    particles
end

"""
    build_simple_cubic_grain(...)

Small idealized grain used in Garrod (2013a). Atoms are placed on a
simple cubic grid with spacing `sigma_A`.
"""
function build_simple_cubic_grain(; radius_atoms::Int = 5, sigma_A::Float64 = 3.2, species::Symbol = :Grain)
    particles = Particle{Float64}[]
    radius_A = radius_atoms * sigma_A
    next_id = 1
    for i in -radius_atoms:radius_atoms
        for j in -radius_atoms:radius_atoms
            for k in -radius_atoms:radius_atoms
                pos = sigma_A .* SVector(float(i), float(j), float(k))
                norm(pos) <= radius_A || continue
                push!(particles, Particle(next_id, species, pos, sigma_A / 2, true))
                next_id += 1
            end
        end
    end
    particles
end

"""
    build_amorphous_shell(...)

Amorphous spherical carbon grain shell following Christianson &
Garrod (2021): generate a cubic grain, hollow the center, compress,
randomly offset, and relax.
"""
function build_amorphous_shell(;
    outer_radius_A::Float64,
    sigma_A::Float64 = 3.2,
    shell_thickness_A::Float64 = 3.5 * 3.2,
    species::Symbol = :GrainCarbon,
    compression::Float64 = 0.75,
)
    max_index = ceil(Int, outer_radius_A / sigma_A)
    particles = Particle{Float64}[]
    inner_radius_A = max(0.0, outer_radius_A - shell_thickness_A)
    next_id = 1
    for i in -max_index:max_index
        for j in -max_index:max_index
            for k in -max_index:max_index
                pos = sigma_A .* SVector(float(i), float(j), float(k))
                r = norm(pos)
                (inner_radius_A <= r <= outer_radius_A) || continue
                pos *= compression
                push!(particles, Particle(next_id, species, pos, sigma_A / 2, true))
                next_id += 1
            end
        end
    end
    rng = MersenneTwister(1234)
    for particle in particles
        direction = sample_unit_vector(rng)
        distance_A = rand(rng) * sigma_A
        particle.position += direction * distance_A
    end
    _relax_fixed_atoms!(particles, sigma_A)
end

function _max_radius(particles::Vector{Particle{Float64}})
    maximum(norm(p.position) for p in particles)
end

"""
    build_porous_grain(...)

Construct a porous carbon grain by hit-and-stick accretion of carbon
atoms onto an amorphous core, following Christianson & Garrod (2021).
"""
function build_porous_grain(;
    core_radius_A::Float64,
    outer_radius_A::Float64,
    sigma_A::Float64 = 3.2,
    species::Symbol = :GrainCarbon,
    seed::Int = 2021,
)
    rng = MersenneTwister(seed)
    particles = build_amorphous_shell(
        outer_radius_A = core_radius_A,
        sigma_A = sigma_A,
        shell_thickness_A = 3.5 * sigma_A,
        species = species,
    )
    pairpotentials = _uniform_grain_pairpotentials(sigma_A)
    boundary = NoBoundary()
    next_id = maximum(p.id for p in particles) + 1
    while _max_radius(particles) < outer_radius_A
        cell_list = build_cell_list(particles, pairpotentials.cutoff_A, boundary)
        sphere_r = _max_radius(particles) + 3 * sigma_A
        start = sample_unit_vector(rng) * sphere_r
        direction = sample_unit_vector(rng)
        dot(direction, start) > 0 && (direction = -direction)
        contact = trace_to_contact(
            particles,
            cell_list,
            boundary,
            start,
            direction,
            sigma_A;
            max_distance_A = 2 * sphere_r,
            step_A = 0.2 * sigma_A,
        )
        contact === nothing && continue
        _, trial = contact
        optimized = optimize_position(
            particles,
            cell_list,
            boundary,
            pairpotentials,
            species,
            trial;
            tol_A = 5e-3,
            maxiter = 100,
        )
        push!(particles, Particle(next_id, species, optimized, sigma_A / 2, true))
        next_id += 1
    end
    particles
end

"""
    build_bcc_substrate(...)

Two-layer BCC substrate used by Clements et al. (2018).
"""
function build_bcc_substrate(;
    nx::Int = 80,
    ny::Int = 80,
    sigma_A::Float64 = 3.546,
    species::Symbol = :Surface,
)
    particles = Particle{Float64}[]
    next_id = 1
    for i in 0:nx-1
        for j in 0:ny-1
            top = SVector((i + 0.0) * sigma_A, (j + 0.0) * sigma_A, 0.0)
            lower = SVector((i + 0.5) * sigma_A, (j + 0.5) * sigma_A, -0.5 * sigma_A)
            push!(particles, Particle(next_id, species, top, sigma_A / 2, true))
            next_id += 1
            push!(particles, Particle(next_id, species, lower, sigma_A / 2, true))
            next_id += 1
        end
    end
    particles
end
