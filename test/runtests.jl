using Test
using MIMICK
using MIMICK: canonical_pair, pair_epsilon_K, pair_potential_K, pair_force_vector,
    local_potential_K, local_force_vector, optimize_position, build_cell_list,
    nearby_indices, distance, displacement, wrap_position, minimum_image,
    bounding_box, sample_unit_vector, rotate_about_axis, trace_to_contact,
    contiguous_partners, bonded_partners, desorption_energy_K, vibrational_frequency_s,
    reaction_probability, diffusion_paths, free_particle, diffuse_position,
    _depletion_fraction, _split_csv_line, _read_table, _validate_toml,
    constant_gas_reservoir, dynamic_gas_reservoir, enumerate_events,
    _find_particle_by_id
using StaticArrays
using Random
using LinearAlgebra

@testset "MIMICK v0.3.0" begin

    # ===================================================================
    # 1. Physical constants and types
    # ===================================================================
    @testset "Physical constants" begin
        @test KB_ERG ≈ 1.380649e-16
        @test AMU_G ≈ 1.66053906660e-24
        @test ANGSTROM_CM ≈ 1e-8
        @test HBAR_ERG_S ≈ 1.054571817e-27
        @test YEAR_S ≈ 365.25 * 24 * 3600.0
    end

    # ===================================================================
    # 2. Data loading — species, reactions, pair potentials, CSV parsing
    # ===================================================================
    @testset "CSV parsing (_split_csv_line)" begin
        @test _split_csv_line("a,b,c") == ["a", "b", "c"]
        @test _split_csv_line("a,,c") == ["a", "", "c"]
        @test _split_csv_line("\"hello, world\",b") == ["hello, world", "b"]
        @test _split_csv_line("a,b,") == ["a", "b", ""]
    end

    @testset "Species database" begin
        species = load_species_database()
        @test haskey(species, :H2O)
        @test haskey(species, :H)
        @test haskey(species, :GrainCarbon)
        @test species[:H].mass_amu ≈ 1.00784
        @test species[:H].radius_A ≈ 1.6
        @test species[:H2O].mass_amu ≈ 18.015
        @test length(species) >= 10  # at least 10 species in the database
    end

    @testset "Reaction networks" begin
        network = water_system_network()
        @test length(network.reactions) == 5
        @test canonical_pair(:O, :H) == (:H, :O)
        @test canonical_pair(:H, :O) == (:H, :O)
        # Check that index contains all unique pairs
        @test haskey(network.index, (:H, :H))
        @test haskey(network.index, (:H, :O))
        @test haskey(network.index, (:H, :OH))
        @test haskey(network.index, (:O, :O))
        @test haskey(network.index, (:OH, :OH))
        # All reactions are barrierless in this network
        for r in network.reactions
            @test r.activation_barrier_K == 0.0
        end

        c21 = christianson2021_network()
        @test length(c21.reactions) >= 50
        # Should contain activated reactions
        @test any(r -> r.activation_barrier_K > 0, c21.reactions)
        # Should contain barrierless reactions
        @test any(r -> r.activation_barrier_K == 0, c21.reactions)
    end

    @testset "Pair potentials — loading and lookup" begin
        pair = clements2018_pairpotentials()
        @test pair_epsilon_K(pair, :H2O, :Surface) ≈ 550.0
        @test pair_epsilon_K(pair, :Surface, :H2O) ≈ 550.0  # symmetry
        @test pair_epsilon_K(pair, :H2O, :H2O) ≈ 850.0

        gpair = garrod2013_pairpotentials()
        @test pair_epsilon_K(gpair, :H2O, :H2O) ≈ 1000.0

        cpair = christianson2021_pairpotentials()
        # min_reference fallback: H-H is not explicit but H-GrainCarbon=45
        @test pair_epsilon_K(cpair, :H, :H) == 45.0
    end

    # ===================================================================
    # 3. Lennard-Jones potential and force
    # ===================================================================
    @testset "LJ potential" begin
        pair = clements2018_pairpotentials()
        sigma = pair.sigma_A
        cutoff = pair.cutoff_A

        # At cutoff, potential is exactly zero
        @test pair_potential_K(850.0, sigma, cutoff, cutoff) == 0.0

        # At sigma, potential is negative (attractive well)
        v_sigma = pair_potential_K(850.0, sigma, cutoff, sigma)
        @test v_sigma < 0.0

        # At r < sigma, potential is positive (repulsive)
        v_close = pair_potential_K(850.0, sigma, cutoff, 0.8 * sigma)
        @test v_close > 0.0

        # Guard against r <= 0
        @test pair_potential_K(850.0, sigma, cutoff, 0.0) == 0.0
        @test pair_potential_K(850.0, sigma, cutoff, -1.0) == 0.0

        # Beyond cutoff is zero
        @test pair_potential_K(850.0, sigma, cutoff, cutoff + 0.1) == 0.0
    end

    @testset "LJ force vector" begin
        pair = clements2018_pairpotentials()
        sigma = pair.sigma_A

        # Force at zero displacement should be zero vector
        fzero = pair_force_vector(pair, :H2O, :H2O, SVector(0.0, 0.0, 0.0))
        @test fzero == zero(SVector{3,Float64})

        # Force at cutoff should be zero
        fc = pair_force_vector(pair, :H2O, :H2O, SVector(pair.cutoff_A, 0.0, 0.0))
        @test fc == zero(SVector{3,Float64})

        # Force at sigma should be along displacement direction (attractive)
        f1 = pair_force_vector(pair, :H2O, :H2O, SVector(1.2 * sigma, 0.0, 0.0))
        @test f1[1] < 0  # attractive — force toward the other particle is negative x
    end

    # ===================================================================
    # 4. Geometry: periodic boundaries, cell lists, ray tracing
    # ===================================================================
    @testset "Periodic boundary geometry" begin
        boundary = PeriodicXYBoundary(10.0, 10.0)

        # wrap_position
        @test wrap_position(SVector(5.0, 5.0, 3.0), boundary) ≈ SVector(5.0, 5.0, 3.0)
        @test wrap_position(SVector(12.0, -1.0, 3.0), boundary) ≈ SVector(2.0, 9.0, 3.0)

        # minimum image
        @test minimum_image(SVector(8.0, 0.0, 0.0), boundary) ≈ SVector(-2.0, 0.0, 0.0)
        @test minimum_image(SVector(-8.0, 0.0, 0.0), boundary) ≈ SVector(2.0, 0.0, 0.0)

        # distance through periodic boundary
        a = SVector(1.0, 1.0, 0.0)
        b = SVector(9.0, 1.0, 0.0)
        @test distance(a, b, boundary) ≈ 2.0  # not 8.0

        # NoBoundary passthrough
        nb = NoBoundary()
        @test wrap_position(SVector(12.0, -1.0, 3.0), nb) ≈ SVector(12.0, -1.0, 3.0)
        @test distance(a, b, nb) ≈ 8.0
    end

    @testset "Cell list construction and lookup" begin
        boundary = PeriodicXYBoundary(20.0, 20.0)
        particles = [
            Particle(1, :A, SVector(1.0, 1.0, 0.0), 1.0, true),
            Particle(2, :A, SVector(19.0, 1.0, 0.0), 1.0, true),  # close to #1 through PBC
            Particle(3, :A, SVector(10.0, 10.0, 0.0), 1.0, true),  # far away
        ]
        cl = build_cell_list(particles, 5.0, boundary)
        neighbors = nearby_indices(particles, cl, SVector(0.5, 1.0, 0.0), boundary)
        # Should find particle 1 (nearby) and particle 2 (nearby through PBC), but not 3
        @test 1 in neighbors
        @test 2 in neighbors
    end

    @testset "Bounding box" begin
        particles = [
            Particle(1, :A, SVector(-5.0, 0.0, 0.0), 1.0, true),
            Particle(2, :A, SVector(5.0, 0.0, 0.0), 1.0, true),
        ]
        mins, maxs = bounding_box(particles; padding_A = 1.0)
        @test mins ≈ SVector(-6.0, -1.0, -1.0)
        @test maxs ≈ SVector(6.0, 1.0, 1.0)
    end

    @testset "Unit vector sampling" begin
        rng = MersenneTwister(42)
        for _ in 1:100
            v = sample_unit_vector(rng)
            @test norm(v) ≈ 1.0 atol=1e-12
        end
    end

    @testset "Rotation about axis" begin
        p = SVector(1.0, 0.0, 0.0)
        origin = SVector(0.0, 0.0, 0.0)
        axis = SVector(0.0, 0.0, 1.0)
        rotated = rotate_about_axis(p, origin, axis, π / 2)
        @test rotated ≈ SVector(0.0, 1.0, 0.0) atol=1e-12
    end

    @testset "Ray-trace contact" begin
        particles = [
            Particle(1, :A, SVector(0.0, 0.0, 0.0), 1.6, true),
        ]
        cl = build_cell_list(particles, 8.0, NoBoundary())
        # Shoot from far away toward origin
        result = trace_to_contact(particles, cl, NoBoundary(),
            SVector(20.0, 0.0, 0.0), SVector(-1.0, 0.0, 0.0), 3.2;
            max_distance_A = 40.0, step_A = 0.5)
        @test result !== nothing
        @test result[1] == 1  # contacted particle 1
        # Shoot in wrong direction
        result2 = trace_to_contact(particles, cl, NoBoundary(),
            SVector(20.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0), 3.2;
            max_distance_A = 40.0, step_A = 0.5)
        @test result2 === nothing
    end

    # ===================================================================
    # 5. Energetics: desorption, vibration, tunneling, diffusion paths
    # ===================================================================
    @testset "Local potential and optimization" begin
        pair = clements2018_pairpotentials()
        boundary = NoBoundary()
        particles = [
            Particle(1, :Surface, SVector(0.0, 0.0, 0.0), 1.6, true),
            Particle(2, :Surface, SVector(pair.sigma_A, 0.0, 0.0), 1.6, true),
        ]
        cl = build_cell_list(particles, pair.cutoff_A, boundary)
        # Equilateral point at distance sigma from both particles: attractive
        probe = SVector(pair.sigma_A / 2, pair.sigma_A * sqrt(3) / 2, 0.0)
        E = local_potential_K(particles, cl, boundary, pair, :H2O, probe)
        @test E < 0.0

        # optimize_position should lower the energy from a nearby start
        start = SVector(pair.sigma_A / 2, pair.sigma_A * sqrt(3) / 2, 0.3)
        optimized = optimize_position(particles, cl, boundary, pair, :H2O, start)
        E_opt = local_potential_K(particles, cl, boundary, pair, :H2O, optimized)
        @test E_opt <= E + 1.0  # optimized should be equal or better
    end

    @testset "Vibrational frequency" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        ν = vibrational_frequency_s(sim, :H, 500.0)
        @test ν > 0.0
        @test isfinite(ν)
        # Zero or negative desorption energy gives zero frequency
        @test vibrational_frequency_s(sim, :H, 0.0) == 0.0
        @test vibrational_frequency_s(sim, :H, -10.0) == 0.0
    end

    @testset "Quantum tunneling probability" begin
        sim = christianson2021_setup(porous = false, size = :small, output_intervals = 2)
        network = sim.config.network
        # Find the H + CO -> HCO reaction (has barrier)
        hco_idx = findfirst(r -> r.reactants == (:CO, :H) || r.reactants == (:H, :CO), network.reactions)
        @test hco_idx !== nothing
        r = network.reactions[hco_idx]
        @test r.activation_barrier_K > 0
        prob = reaction_probability(sim, r)
        @test 0 < prob < 1

        # Barrierless reactions have probability 1
        r_barrierless = first(r for r in network.reactions if r.activation_barrier_K == 0)
        @test reaction_probability(sim, r_barrierless) == 1.0
    end

    # ===================================================================
    # 6. Grain builders
    # ===================================================================
    @testset "Simple cubic grain" begin
        particles = build_simple_cubic_grain(radius_atoms = 3, sigma_A = 3.2, species = :Grain)
        @test length(particles) > 0
        @test all(p.fixed for p in particles)
        @test all(p.species == :Grain for p in particles)
        # All positions should be within radius
        radius_A = 3 * 3.2
        @test all(norm(p.position) <= radius_A + 0.01 for p in particles)
        # Unique IDs
        ids = [p.id for p in particles]
        @test length(unique(ids)) == length(ids)
    end

    @testset "BCC substrate" begin
        particles = build_bcc_substrate(nx = 4, ny = 4, sigma_A = 3.546, species = :Surface)
        @test length(particles) == 2 * 4 * 4  # two layers
        @test all(p.fixed for p in particles)
    end

    @testset "Amorphous shell" begin
        particles = build_amorphous_shell(outer_radius_A = 20.0, sigma_A = 3.2)
        @test length(particles) > 0
        @test all(p.fixed for p in particles)
    end

    # ===================================================================
    # 7. Gas reservoir
    # ===================================================================
    @testset "Constant gas reservoir" begin
        gas = constant_gas_reservoir(Dict(:H => 4.0, :O => 5.4))
        @test gas.number_densities_cm3[:H] ≈ 4.0
        @test gas.representative_volume_cm3 === nothing
        @test _depletion_fraction(gas) == 0.0
    end

    @testset "Dynamic gas reservoir" begin
        gas = dynamic_gas_reservoir(
            Dict(:H => 0.5, :O => 2.7e-4),
            1_000_000, 1.0;
            tracked_depletion = [:O],
        )
        @test gas.representative_volume_cm3 ≈ 1.0e6
        @test gas.remaining_counts[:O] > 0  # 270 counts at this scale
        @test _depletion_fraction(gas) == 0.0  # nothing consumed yet
    end

    # ===================================================================
    # 8. Preset constructors and simulation stepping
    # ===================================================================
    @testset "Garrod 2013 preset" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        @test sim.config.deposition isa SphericalDeposition
        @test sim.config.temperature_K ≈ 10.0
        @test sim.config.binding_mode == :bond_window_sum_epsilon
        @test length(sim.state.snapshots) == 1  # initial snapshot
        @test sim.state.event_index == 0

        # Step the simulation
        @test step!(sim)
        @test sim.state.event_index == 1
        @test sim.state.time_s > 0.0
    end

    @testset "Clements 2018 preset" begin
        sim = clements2018_setup(surface_size = (8, 8), monolayers = 1, output_points = 2)
        @test sim.config.deposition isa PlanarDeposition
        @test sim.config.relaxation !== nothing
        @test sim.config.relaxation.alpha ≈ 0.7
        @test sim.config.relaxation.beta ≈ 0.75
        @test sim.config.boundary isa PeriodicXYBoundary
        @test step!(sim)
        @test length(sim.state.particles) >= 2 * 8 * 8
    end

    @testset "Christianson 2021 preset" begin
        sim = christianson2021_setup(porous = false, size = :small, output_intervals = 2)
        @test sim.config.deposition isa SphericalDeposition
        @test :H2 in sim.state.gas.excluded_adsorption
        @test :H in sim.state.gas.fixed_species
        @test step!(sim)
        @test any(p.species == :GrainCarbon for p in sim.state.particles)
    end

    @testset "Event enumeration" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        events = enumerate_events(sim)
        @test length(events) > 0
        # Should have at least adsorption events
        @test any(e -> e.kind == Adsorption, events)
        # All rates should be positive
        @test all(e -> e.rate_s >= 0, events)
    end

    @testset "Multi-step Garrod run" begin
        sim = garrod2013_setup(
            gas_density_cm3 = 2.0e4,
            temperature_K = 10.0,
            grain_radius_atoms = 3,
            end_time_yr = 1.0e-3,
            output_points = 5,
            random_seed = 42,
        )
        run!(sim)
        @test sim.state.event_index > 0
        @test sim.state.time_s > 0.0
        counts = species_counts(sim; include_fixed = true)
        @test sum(values(counts)) > 0  # at least grain particles remain
    end

    # ===================================================================
    # 9. Analysis: species counts, porosity, density, XYZ export
    # ===================================================================
    @testset "Species counts" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        step!(sim); step!(sim)
        c = species_counts(sim)
        c_with_fixed = species_counts(sim; include_fixed = true)
        @test sum(values(c_with_fixed)) >= sum(values(c))
    end

    @testset "XYZ export" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        step!(sim)
        mktempdir() do dir
            path = joinpath(dir, "test.xyz")
            export_xyz(path, sim)
            @test isfile(path)
            lines = readlines(path)
            natoms = parse(Int, lines[1])
            @test natoms == length(sim.state.particles)
            @test startswith(lines[2], "MIMICK snapshot")
            @test length(lines) == natoms + 2

            # Without fixed
            path2 = joinpath(dir, "test_nofixed.xyz")
            export_xyz(path2, sim; include_fixed = false)
            lines2 = readlines(path2)
            natoms2 = parse(Int, lines2[1])
            @test natoms2 <= natoms
        end
    end

    @testset "Voxel porosity" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        pm = voxel_porosity(sim)
        @test pm isa PorosityMetrics
        @test 0 <= pm.total_void_fraction <= 1
        @test 0 <= pm.accessible_void_fraction <= 1
        @test 0 <= pm.enclosed_void_fraction <= 1
        @test pm.total_void_fraction ≈ pm.accessible_void_fraction + pm.enclosed_void_fraction atol=1e-10
    end

    # ===================================================================
    # 10. TOML configuration and validation
    # ===================================================================
    @testset "TOML validation" begin
        # Valid config
        valid = Dict{String,Any}("scenario" => "garrod2013", "physics" => Dict{String,Any}("temperature_K" => 10.0))
        @test _validate_toml(valid, "test.toml") === nothing

        # Invalid scenario
        bad_scenario = Dict{String,Any}("scenario" => "unknown")
        @test_throws ErrorException _validate_toml(bad_scenario, "test.toml")

        # Negative temperature
        bad_temp = Dict{String,Any}("scenario" => "garrod2013", "physics" => Dict{String,Any}("temperature_K" => -5.0))
        @test_throws ErrorException _validate_toml(bad_temp, "test.toml")

        # Bad alpha
        bad_alpha = Dict{String,Any}("scenario" => "clements2018", "relaxation" => Dict{String,Any}("alpha" => 1.5))
        @test_throws ErrorException _validate_toml(bad_alpha, "test.toml")

        # Bad grain size
        bad_size = Dict{String,Any}("scenario" => "christianson2021", "grain" => Dict{String,Any}("size" => "huge"))
        @test_throws ErrorException _validate_toml(bad_size, "test.toml")
    end

    @testset "TOML workflow and output bundle" begin
        mktempdir() do dir
            escaped_dir = replace(dir, "\\" => "\\\\")
            cfg_path = joinpath(dir, "mini_clements.toml")
            write(
                cfg_path,
                """
                scenario = "clements2018"
                seed = 7

                [physics]
                temperature_K = 20.0
                deposition_rate_cm2_s = 1.0e12
                angle_mode = "fixed"
                incidence_angle_deg = 30.0

                [grain]
                surface_nx = 4
                surface_ny = 4
                monolayers = 1

                [relaxation]
                alpha = 0.7
                beta = 0.75

                [run]
                output_points = 16
                max_events = 6

                [lennard_jones]
                sigma_A = 3.4
                cutoff_factor = 2.5

                [lennard_jones.epsilon_K]
                "H2O-H2O" = 825.0
                "Surface-H2O" = 575.0

                [output]
                directory = "$(escaped_dir)"
                prefix = "testrun"
                include_fixed_xyz = false
                """,
            )

            sim = load_simulation_from_toml(cfg_path)
            @test sim.config.deposition isa PlanarDeposition
            @test sim.config.max_events == 6
            @test sim.config.pairpotentials.sigma_A ≈ 3.4
            @test pair_epsilon_K(sim.config.pairpotentials, :Surface, :H2O) ≈ 575.0

            finished = run_from_toml(cfg_path)
            @test finished.state.event_index <= 6

            xyz_path = joinpath(dir, "testrun_final.xyz")
            csv_path = joinpath(dir, "testrun_snapshots.csv")
            summary_path = joinpath(dir, "testrun_summary.txt")
            @test isfile(xyz_path)
            @test isfile(csv_path)
            @test isfile(summary_path)

            csv_content = read(csv_path, String)
            @test occursin("density_g_cm3", csv_content)
            @test occursin("time_s", csv_content)
            @test count('\n', csv_content) >= 2  # header + at least one data row

            @test occursin("MIMICK simulation summary", read(summary_path, String))
        end
    end

    @testset "Garrod TOML workflow" begin
        mktempdir() do dir
            escaped_dir = replace(dir, "\\" => "\\\\")
            cfg_path = joinpath(dir, "garrod_mini.toml")
            write(cfg_path, """
                scenario = "garrod2013"
                seed = 99
                [physics]
                temperature_K = 10.0
                gas_density_cm3 = 2.0e4
                [grain]
                radius_atoms = 3
                [run]
                end_time_yr = 1.0e-4
                output_points = 3
                max_events = 50
                [output]
                directory = "$(escaped_dir)"
                prefix = "garrod_test"
                """)
            sim = run_from_toml(cfg_path)
            @test sim.state.event_index > 0
            @test isfile(joinpath(dir, "garrod_test_final.xyz"))
            @test isfile(joinpath(dir, "garrod_test_snapshots.csv"))
            @test isfile(joinpath(dir, "garrod_test_summary.txt"))
        end
    end

    # ===================================================================
    # 11. Save/load output bundle
    # ===================================================================
    @testset "save_run_outputs" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        step!(sim); step!(sim); step!(sim)
        mktempdir() do dir
            result = save_run_outputs(dir, sim; prefix = "test_output")
            @test isfile(result.xyz)
            @test isfile(result.csv)
            @test isfile(result.summary)
            @test endswith(result.xyz, ".xyz")
            @test endswith(result.csv, ".csv")
            @test endswith(result.summary, ".txt")
        end
    end

    # ===================================================================
    # 12. Particle tracking by ID
    # ===================================================================
    @testset "Particle ID tracking" begin
        sim = garrod2013_setup(end_time_yr = 1.0e-6, output_points = 2)
        @test length(sim.state.particles) > 0
        first_id = sim.state.particles[1].id
        idx = _find_particle_by_id(sim, first_id)
        @test idx == 1
        @test _find_particle_by_id(sim, -999) === nothing
    end

end  # top-level testset
