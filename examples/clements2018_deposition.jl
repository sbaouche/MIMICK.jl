using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using MIMICK

sim = clements2018_setup(
    surface_size = (40, 40),
    monolayers = 5,
    temperature_K = 30.0,
    deposition_rate_cm2_s = 1.0e13,
    angle_mode = :background,
    incidence_angle_deg = 60.0,
    alpha = 0.7,
    beta = 0.75,
    output_points = 20,
    random_seed = 21,
)

run!(sim)

println("Clements 2018-style deposition complete")
println("Successful H2O depositions: ", get(sim.state.deposition_successes, :H2O, 0))
println("Final density (g cm^-3): ", column_density(sim))

outpath = joinpath(@__DIR__, "clements2018_final.xyz")
export_xyz(outpath, sim)
println("Wrote final coordinates to ", outpath)
