using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using MIMICK

if isempty(ARGS)
    error("Usage: julia examples/run_from_config.jl <config.toml>")
end

config_path = abspath(ARGS[1])
sim = run_from_toml(config_path)
println("Completed run from ", config_path)
println("Final time (yr): ", sim.state.time_s / YEAR_S)
