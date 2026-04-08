"""
    species_counts(sim; include_fixed = false)

Count particles by species in the current simulation state. By default
only mobile species are counted; set `include_fixed = true` to include
the static grain or substrate atoms.
"""
function species_counts(sim::Simulation; include_fixed::Bool = false)
    counts = Dict{Symbol,Int}()
    for particle in sim.state.particles
        (!include_fixed && particle.fixed) && continue
        counts[particle.species] = get(counts, particle.species, 0) + 1
    end
    counts
end

"""
    free_species_counts(sim)

Count only particles that currently have at least one available
diffusion path, which is a useful proxy for chemically accessible
surface populations.
"""
function free_species_counts(sim::Simulation)
    cell_list = build_cell_list(sim.state.particles, sim.config.pairpotentials.cutoff_A, sim.config.boundary)
    counts = Dict{Symbol,Int}()
    for idx in eachindex(sim.state.particles)
        particle = sim.state.particles[idx]
        particle.fixed && continue
        free_particle(sim, idx; cell_list = cell_list) || continue
        counts[particle.species] = get(counts, particle.species, 0) + 1
    end
    counts
end

function _depletion_fraction(gas::GasReservoir)
    isempty(gas.tracked_depletion_species) && return 0.0
    initial_total = 0.0
    remaining_total = 0.0
    for species in gas.tracked_depletion_species
        initial_total += get(gas.initial_counts, species, 0)
        remaining_total += get(gas.remaining_counts, species, 0)
    end
    initial_total == 0 && return 0.0
    clamp((initial_total - remaining_total) / initial_total, 0.0, 1.0)
end

"""
    column_density(sim)

Density metric of Clements et al. (2018): tile the substrate into
columns of base size `sigma x sigma` and use the tallest occupied height
in each column.
"""
function column_density(sim::Simulation)
    boundary = sim.config.boundary
    boundary isa PeriodicXYBoundary || return missing
    sigma_A = sim.config.pairpotentials.sigma_A
    nx = max(1, floor(Int, boundary.lx_A / sigma_A))
    ny = max(1, floor(Int, boundary.ly_A / sigma_A))
    heights = fill(0.0, nx, ny)
    total_mass_g = 0.0
    for particle in sim.state.particles
        particle.fixed && continue
        i = clamp(floor(Int, mod(particle.position[1], boundary.lx_A) / sigma_A) + 1, 1, nx)
        j = clamp(floor(Int, mod(particle.position[2], boundary.ly_A) / sigma_A) + 1, 1, ny)
        heights[i, j] = max(heights[i, j], particle.position[3] + particle.radius_A)
        total_mass_g += sim.config.species[particle.species].mass_amu * AMU_G
    end
    volume_A3 = sigma_A^2 * sum(heights)
    volume_cm3 = volume_A3 * ANGSTROM_CM^3
    volume_cm3 == 0 && return missing
    total_mass_g / volume_cm3
end

"""
    voxel_porosity(sim; spacing_A = nothing, include_fixed = true)

Estimate total, accessible, and enclosed void fractions with a simple
voxelization of the final structure. This diagnostic is intended for
comparisons between porous and non-porous grains rather than as a
high-precision geometric measurement.
"""
function voxel_porosity(sim::Simulation; spacing_A::Union{Nothing,Float64} = nothing, include_fixed::Bool = true)
    particles = include_fixed ? sim.state.particles : [p for p in sim.state.particles if !p.fixed]
    isempty(particles) && return PorosityMetrics(0.0, 0.0, 0.0)
    spacing = something(spacing_A, sim.config.pairpotentials.sigma_A / 2)
    mins, maxs = bounding_box(particles; padding_A = 2 * spacing)
    dims = ceil.(Int, (maxs - mins) ./ spacing) .+ 1
    occupied = falses(dims...)
    for particle in particles
        rel = (particle.position .- mins) ./ spacing
        center = floor.(Int, rel) .+ 1
        radius_cells = ceil(Int, particle.radius_A / spacing) + 1
        for i in max(1, center[1] - radius_cells):min(dims[1], center[1] + radius_cells)
            for j in max(1, center[2] - radius_cells):min(dims[2], center[2] + radius_cells)
                for k in max(1, center[3] - radius_cells):min(dims[3], center[3] + radius_cells)
                    voxel_center = mins + spacing .* SVector(i - 0.5, j - 0.5, k - 0.5)
                    norm(voxel_center - particle.position) <= particle.radius_A || continue
                    occupied[i, j, k] = true
                end
            end
        end
    end
    accessible = falses(dims...)
    queue = NTuple{3,Int}[]
    for i in 1:dims[1], j in 1:dims[2], k in 1:dims[3]
        on_edge = i == 1 || j == 1 || k == 1 || i == dims[1] || j == dims[2] || k == dims[3]
        on_edge || continue
        occupied[i, j, k] && continue
        accessible[i, j, k] && continue
        accessible[i, j, k] = true
        push!(queue, (i, j, k))
    end
    head = 1
    while head <= length(queue)
        i, j, k = queue[head]
        head += 1
        for (di, dj, dk) in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
            ii, jj, kk = i + di, j + dj, k + dk
            1 <= ii <= dims[1] || continue
            1 <= jj <= dims[2] || continue
            1 <= kk <= dims[3] || continue
            occupied[ii, jj, kk] && continue
            accessible[ii, jj, kk] && continue
            accessible[ii, jj, kk] = true
            push!(queue, (ii, jj, kk))
        end
    end
    total_cells = length(occupied)
    void_cells = count(!, occupied)
    accessible_void = count(accessible)
    enclosed_void = void_cells - accessible_void
    PorosityMetrics(void_cells / total_cells, accessible_void / total_cells, enclosed_void / total_cells)
end

"""
    export_xyz(path, sim; include_fixed = true)

Write the current structure to an XYZ file for visualization in tools
such as VMD, OVITO, or ASE.
"""
function export_xyz(path::AbstractString, sim::Simulation; include_fixed::Bool = true)
    particles = include_fixed ? sim.state.particles : [p for p in sim.state.particles if !p.fixed]
    open(path, "w") do io
        println(io, length(particles))
        println(io, "MIMICK snapshot at t=$(sim.state.time_s) s")
        for particle in particles
            println(io, "$(particle.species) $(particle.position[1]) $(particle.position[2]) $(particle.position[3])")
        end
    end
    path
end

function record_snapshot!(sim::Simulation)
    density = sim.config.record_density ? column_density(sim) : missing
    porosity = sim.config.record_porosity ? voxel_porosity(sim) : nothing
    push!(
        sim.state.snapshots,
        Snapshot(
            sim.state.time_s,
            sim.state.event_index,
            _depletion_fraction(sim.state.gas),
            species_counts(sim),
            free_species_counts(sim),
            density,
            porosity === nothing ? missing : porosity.total_void_fraction,
            porosity === nothing ? missing : porosity.enclosed_void_fraction,
        ),
    )
    nothing
end
