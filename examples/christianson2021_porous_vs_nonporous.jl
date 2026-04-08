using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using MIMICK

nonporous = christianson2021_setup(
    porous = false,
    size = :small,
    output_intervals = 25,
    random_seed = 34,
)

porous = christianson2021_setup(
    porous = true,
    size = :medium,
    output_intervals = 25,
    random_seed = 35,
)

run!(nonporous)
run!(porous)

println("Christianson 2021-style chemistry complete")
println("Non-porous final composition: ", species_counts(nonporous))
println("Porous final composition: ", species_counts(porous))
println("Non-porous free-species counts: ", free_species_counts(nonporous))
println("Porous free-species counts: ", free_species_counts(porous))

export_xyz(joinpath(@__DIR__, "christianson2021_nonporous.xyz"), nonporous)
export_xyz(joinpath(@__DIR__, "christianson2021_porous.xyz"), porous)
