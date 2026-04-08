function wrap_position(position::SVector{3,T}, boundary::AbstractBoundary) where {T}
    position
end

function wrap_position(position::SVector{3,T}, boundary::PeriodicXYBoundary{T}) where {T}
    x = mod(position[1], boundary.lx_A)
    y = mod(position[2], boundary.ly_A)
    SVector{3,T}(x, y, position[3])
end

function minimum_image(delta::SVector{3,T}, boundary::AbstractBoundary) where {T}
    delta
end

function minimum_image(delta::SVector{3,T}, boundary::PeriodicXYBoundary{T}) where {T}
    dx = delta[1]
    dy = delta[2]
    if dx > boundary.lx_A / 2
        dx -= boundary.lx_A
    elseif dx < -boundary.lx_A / 2
        dx += boundary.lx_A
    end
    if dy > boundary.ly_A / 2
        dy -= boundary.ly_A
    elseif dy < -boundary.ly_A / 2
        dy += boundary.ly_A
    end
    SVector{3,T}(dx, dy, delta[3])
end

displacement(a::SVector{3,T}, b::SVector{3,T}, boundary::AbstractBoundary) where {T} =
    minimum_image(b - a, boundary)

distance(a::SVector{3,T}, b::SVector{3,T}, boundary::AbstractBoundary) where {T} =
    norm(displacement(a, b, boundary))

function bounding_box(particles::Vector{Particle{T}}; padding_A::T = zero(T)) where {T}
    if isempty(particles)
        return SVector{3,T}(zero(T), zero(T), zero(T)), SVector{3,T}(one(T), one(T), one(T))
    end
    mins = particles[1].position
    maxs = particles[1].position
    for particle in particles
        mins = min.(mins, particle.position)
        maxs = max.(maxs, particle.position)
    end
    mins -= SVector{3,T}(padding_A, padding_A, padding_A)
    maxs += SVector{3,T}(padding_A, padding_A, padding_A)
    mins, maxs
end

function _cell_index(
    position::SVector{3,T},
    min_corner::SVector{3,T},
    cell_size_A::T,
    dims::NTuple{3,Int},
    boundary::AbstractBoundary,
) where {T}
    wrapped = wrap_position(position, boundary)
    rel = wrapped - min_corner
    idx = floor.(Int, rel ./ cell_size_A) .+ 1
    ix = clamp(idx[1], 1, dims[1])
    iy = clamp(idx[2], 1, dims[2])
    iz = clamp(idx[3], 1, dims[3])
    (ix, iy, iz)
end

function build_cell_list(
    particles::Vector{Particle{T}},
    cutoff_A::T,
    boundary::AbstractBoundary;
    padding_A::T = cutoff_A,
) where {T}
    min_corner, max_corner = if boundary isa PeriodicXYBoundary{T}
        zmin = minimum(p.position[3] for p in particles) - padding_A
        zmax = maximum(p.position[3] for p in particles) + padding_A
        (
            SVector{3,T}(zero(T), zero(T), zmin),
            SVector{3,T}(boundary.lx_A, boundary.ly_A, zmax),
        )
    else
        bounding_box(particles; padding_A = padding_A)
    end
    span = max_corner - min_corner
    dims = (
        max(1, ceil(Int, span[1] / cutoff_A)),
        max(1, ceil(Int, span[2] / cutoff_A)),
        max(1, ceil(Int, span[3] / cutoff_A)),
    )
    buckets = Dict{NTuple{3,Int},Vector{Int}}()
    for (idx, particle) in pairs(particles)
        cell = _cell_index(particle.position, min_corner, cutoff_A, dims, boundary)
        push!(get!(buckets, cell, Int[]), idx)
    end
    (; min_corner, dims, buckets, cell_size_A = cutoff_A)
end

function nearby_indices(
    particles::Vector{Particle{T}},
    cell_list,
    position::SVector{3,T},
    boundary::AbstractBoundary,
) where {T}
    center = _cell_index(position, cell_list.min_corner, cell_list.cell_size_A, cell_list.dims, boundary)
    result = Int[]
    for dx in -1:1, dy in -1:1, dz in -1:1
        ix = center[1] + dx
        iy = center[2] + dy
        iz = center[3] + dz
        if boundary isa PeriodicXYBoundary
            ix = mod1(ix, cell_list.dims[1])
            iy = mod1(iy, cell_list.dims[2])
        end
        (1 <= ix <= cell_list.dims[1]) || continue
        (1 <= iy <= cell_list.dims[2]) || continue
        (1 <= iz <= cell_list.dims[3]) || continue
        append!(result, get(cell_list.buckets, (ix, iy, iz), Int[]))
    end
    result
end

function sample_unit_vector(rng::AbstractRNG)
    z = 2 * rand(rng) - 1
    phi = 2π * rand(rng)
    rxy = sqrt(max(0.0, 1 - z^2))
    SVector(rxy * cos(phi), rxy * sin(phi), z)
end

function sample_background_direction(rng::AbstractRNG)
    mu = rand(rng)
    phi = 2π * rand(rng)
    rxy = sqrt(max(0.0, 1 - mu^2))
    SVector(rxy * cos(phi), rxy * sin(phi), -mu)
end

sample_fixed_direction(theta_rad::Real, azimuth_rad::Real) =
    SVector(sin(theta_rad) * cos(azimuth_rad), sin(theta_rad) * sin(azimuth_rad), -cos(theta_rad))

function rotate_about_axis(
    point::SVector{3,T},
    axis_origin::SVector{3,T},
    axis_unit::SVector{3,T},
    angle_rad::T,
) where {T}
    rel = point - axis_origin
    c = cos(angle_rad)
    s = sin(angle_rad)
    term1 = rel * c
    term2 = cross(axis_unit, rel) * s
    term3 = axis_unit * dot(axis_unit, rel) * (one(T) - c)
    axis_origin + term1 + term2 + term3
end

"""
    trace_to_contact(...)

March a trial trajectory until it contacts an existing particle. This is
used for adsorption, re-accretion after desorption, and the construction
of porous grains. The papers describe the trajectories geometrically but
do not give a closed-form intersection algorithm, so a short-step ray
march is used here.
"""
function trace_to_contact(
    particles::Vector{Particle{T}},
    cell_list,
    boundary::AbstractBoundary,
    start::SVector{3,T},
    direction::SVector{3,T},
    contact_distance_A::T;
    max_distance_A::T,
    step_A::T,
    ignore_indices::Tuple{Vararg{Int}} = (),
) where {T}
    direction_norm = norm(direction)
    direction_norm == 0 && return nothing
    d = direction / direction_norm
    position = wrap_position(start, boundary)
    travelled = zero(T)
    ignore = Set(ignore_indices)
    while travelled <= max_distance_A
        for idx in nearby_indices(particles, cell_list, position, boundary)
            idx in ignore && continue
            if distance(position, particles[idx].position, boundary) <= contact_distance_A
                return (idx, position)
            end
        end
        position = wrap_position(position + step_A * d, boundary)
        travelled += step_A
    end
    nothing
end
