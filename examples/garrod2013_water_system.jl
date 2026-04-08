using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using MIMICK

sim = garrod2013_setup(
    gas_density_cm3 = 2.0e4,
    temperature_K = 10.0,
    grain_radius_atoms = 5,
    end_time_yr = 5.0,
    output_points = 25,
    random_seed = 13,
)

run!(sim)

println("Garrod 2013a-style water system complete")
println("Final time (yr): ", sim.state.time_s / YEAR_S)
println("Surface composition: ", species_counts(sim))

outpath = joinpath(@__DIR__, "garrod2013_final.xyz")
export_xyz(outpath, sim)
println("Wrote final coordinates to ", outpath)
