canonical_pair(a::Symbol, b::Symbol) = string(a) <= string(b) ? (a, b) : (b, a)

"""
    datapath(parts...)

Resolve a path inside the package `data/` directory.
"""
datapath(parts...) = normpath(joinpath(@__DIR__, "..", "data", parts...))

function _split_csv_line(line::AbstractString)
    # Minimal CSV split that handles double-quoted fields containing commas.
    fields = SubString{String}[]
    i = firstindex(line)
    while i <= lastindex(line)
        if line[i] == '"'
            # Quoted field — scan to closing quote
            j = nextind(line, i)
            while j <= lastindex(line) && line[j] != '"'
                j = nextind(line, j)
            end
            push!(fields, SubString(line, nextind(line, i), prevind(line, j)))
            # Skip closing quote and comma
            j = j <= lastindex(line) ? nextind(line, j) : j
            i = j <= lastindex(line) && line[j] == ',' ? nextind(line, j) : j
        else
            j = findnext(',', line, i)
            if j === nothing
                push!(fields, SubString(line, i, lastindex(line)))
                break
            else
                push!(fields, SubString(line, i, prevind(line, j)))
                i = nextind(line, j)
                # Trailing comma produces an empty last field
                if i > lastindex(line)
                    push!(fields, SubString(line, i, i - 1))
                end
            end
        end
    end
    fields
end

function _read_table(path::AbstractString)
    lines = String[]
    for line in readlines(path)
        stripped = strip(line)
        isempty(stripped) && continue
        startswith(stripped, "#") && continue
        push!(lines, stripped)
    end
    isempty(lines) && return Dict{Symbol,String}[]
    header = Symbol.(_split_csv_line(first(lines)))
    rows = Dict{Symbol,String}[]
    for line in Iterators.drop(lines, 1)
        cols = _split_csv_line(line)
        if length(cols) < length(header)
            append!(cols, fill(SubString(""), length(header) - length(cols)))
        elseif length(cols) > length(header)
            # Tolerate extra trailing fields (e.g. trailing commas) — truncate
            cols = cols[1:length(header)]
        end
        row = Dict{Symbol,String}()
        for (key, value) in zip(header, cols)
            row[key] = strip(String(value))
        end
        push!(rows, row)
    end
    rows
end

"""
    load_species_database([path])

Load the species-property table used by the MIMICK reconstruction.
Masses are stored in atomic mass units and radii in Angstrom, matching
the conventions used throughout the package.
"""
function load_species_database(path::AbstractString = datapath("species.csv"))
    species = Dict{Symbol,SpeciesDef{Float64}}()
    for row in _read_table(path)
        name = Symbol(row[:name])
        species[name] = SpeciesDef(
            name = name,
            mass_amu = parse(Float64, row[:mass_amu]),
            radius_A = parse(Float64, row[:radius_A]),
        )
    end
    species
end

"""
    load_reaction_network(path)

Load a two-body surface reaction network from CSV. Each row provides the
reactants, up to two products, and optional activation-barrier metadata.
"""
function load_reaction_network(path::AbstractString)
    reactions = Reaction{Float64}[]
    index = Dict{Tuple{Symbol,Symbol},Vector{Int}}()
    for row in _read_table(path)
        reactants = (Symbol(row[:reactant1]), Symbol(row[:reactant2]))
        p1 = isempty(row[:product1]) ? nothing : Symbol(row[:product1])
        p2 = isempty(row[:product2]) ? nothing : Symbol(row[:product2])
        barrier = isempty(row[:activation_barrier_K]) ? 0.0 : parse(Float64, row[:activation_barrier_K])
        width = isempty(row[:barrier_width_A]) ? 0.0 : parse(Float64, row[:barrier_width_A])
        push!(reactions, Reaction(reactants, (p1, p2), barrier, width, row[:source]))
        key = canonical_pair(reactants[1], reactants[2])
        push!(get!(index, key, Int[]), length(reactions))
    end
    ReactionNetwork(reactions, index)
end

"""
    load_pair_potential_set(path; kwargs...)

Load a Lennard-Jones interaction table from CSV and attach the shared
geometric parameters needed by the off-lattice event engine.
"""
function load_pair_potential_set(
    path::AbstractString;
    sigma_A::Real,
    cutoff_factor::Real = 2.5,
    contiguous_factor::Real = 1.5,
    bond_window::Tuple{Real,Real} = (0.0, cutoff_factor * sigma_A),
    fallback::Symbol = :explicit_only,
    reference_species::Union{Nothing,Symbol} = nothing,
    source::String = basename(path),
)
    explicit = Dict{Tuple{Symbol,Symbol},Float64}()
    for row in _read_table(path)
        s1 = Symbol(row[:species1])
        s2 = Symbol(row[:species2])
        explicit[canonical_pair(s1, s2)] = parse(Float64, row[:epsilon_K])
    end
    PairPotentialSet(
        explicit,
        float(sigma_A),
        float(cutoff_factor * sigma_A),
        float(contiguous_factor * sigma_A),
        float(bond_window[1]),
        float(bond_window[2]),
        fallback,
        reference_species,
        source,
    )
end

"""
    water_system_network()

Return the compact H/O water-formation network used in the original
Garrod (2013a) MIMICK demonstration.
"""
water_system_network() = load_reaction_network(datapath("networks", "water_system.csv"))

"""
    christianson2021_network()

Return the larger surface-chemistry network used for the porous versus
non-porous grain study of Christianson and Garrod (2021).
"""
christianson2021_network() = load_reaction_network(datapath("networks", "christianson2021.csv"))

"""
    garrod2013_pairpotentials()

Pair-potential defaults for the small-grain Garrod (2013a) setup.
"""
function garrod2013_pairpotentials()
    load_pair_potential_set(
        datapath("pairpotentials", "garrod2013.csv");
        sigma_A = 3.2,
        cutoff_factor = 2.5,
        contiguous_factor = 1.1,
        bond_window = (0.9 * 3.2, 1.1 * 3.2),
        fallback = :explicit_only,
        source = "Garrod 2013a Table 1",
    )
end

"""
    clements2018_pairpotentials()

Pair-potential defaults for the periodic water-deposition setup of
Clements et al. (2018).
"""
function clements2018_pairpotentials()
    load_pair_potential_set(
        datapath("pairpotentials", "clements2018.csv");
        sigma_A = 3.546,
        cutoff_factor = 2.5,
        contiguous_factor = 1.5,
        bond_window = (0.0, 2.5 * 3.546),
        fallback = :explicit_only,
        source = "Clements et al. 2018",
    )
end

"""
    christianson2021_pairpotentials()

Pair-potential defaults for the porous and non-porous grain chemistry
models of Christianson and Garrod (2021).
"""
function christianson2021_pairpotentials()
    load_pair_potential_set(
        datapath("pairpotentials", "christianson2021.csv");
        sigma_A = 3.2,
        cutoff_factor = 2.5,
        contiguous_factor = 1.5,
        bond_window = (0.0, 2.5 * 3.2),
        fallback = :min_reference,
        reference_species = :GrainCarbon,
        source = "Christianson & Garrod 2021 Table 3",
    )
end
