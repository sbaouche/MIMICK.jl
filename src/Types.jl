const KB_ERG = 1.380649e-16
const AMU_G = 1.66053906660e-24
const ANGSTROM_CM = 1e-8
const HBAR_ERG_S = 1.054571817e-27
const N_SURFACE_CM2 = 1.0e15
const YEAR_S = 365.25 * 24 * 3600.0

"""
    SpeciesDef

Single-species physical properties used throughout the model.
All particles are spherical, following Garrod (2013a), with the
default radius set from the data tables to 1.6 A.
"""
Base.@kwdef struct SpeciesDef{T<:Real}
    name::Symbol
    mass_amu::T
    radius_A::T
end

"""
    Reaction

Two-body surface reaction with up to two products. Activation barriers
and barrier widths are taken directly from the literature tables when
present. A missing second product is encoded as `nothing`.
"""
struct Reaction{T<:Real}
    reactants::NTuple{2,Symbol}
    products::NTuple{2,Union{Symbol,Nothing}}
    activation_barrier_K::T
    barrier_width_A::T
    source::String
end

"""
    ReactionNetwork

Data-driven reaction set together with a lookup index on the unordered
reactant pair.
"""
struct ReactionNetwork{T<:Real}
    reactions::Vector{Reaction{T}}
    index::Dict{Tuple{Symbol,Symbol},Vector{Int}}
end

"""
    PairPotentialSet

Pairwise Lennard-Jones interaction set. Pair energies are stored in
Kelvin, matching the convention used in all three papers. When an
explicit value is missing, `fallback = :min_reference` uses the lower
of the two species' interactions with `reference_species`, following
the construction used by Garrod (2013a) and Christianson & Garrod
(2021) for unspecified pairs.
"""
struct PairPotentialSet{T<:Real}
    explicit::Dict{Tuple{Symbol,Symbol},T}
    sigma_A::T
    cutoff_A::T
    contiguous_A::T
    bond_min_A::T
    bond_max_A::T
    fallback::Symbol
    reference_species::Union{Nothing,Symbol}
    source::String
end

abstract type AbstractBoundary end

struct NoBoundary <: AbstractBoundary end

"""
    PeriodicXYBoundary

Lateral periodic boundary conditions for the BCC slab geometry of
Clements et al. (2018). The `z` direction remains open.
"""
struct PeriodicXYBoundary{T<:Real} <: AbstractBoundary
    lx_A::T
    ly_A::T
end

abstract type AbstractDepositionModel{T<:Real} end

"""
    SphericalDeposition

Gas-phase accretion onto a bounded spherical grain or grain+mantle,
following Garrod (2013a). Species-specific accretion rates are computed
from gas densities and thermal velocities.
"""
struct SphericalDeposition{T<:Real} <: AbstractDepositionModel{T}
    gas_species::Vector{Symbol}
    bounding_margin_A::T
end

"""
    PlanarDeposition

Direct deposition onto a slab substrate with optional background
deposition or fixed-angle incidence, following Clements et al. (2018).
"""
struct PlanarDeposition{T<:Real} <: AbstractDepositionModel{T}
    species::Symbol
    flux_cm2_s::T
    start_height_A::T
    angle_mode::Symbol
    incidence_theta_rad::T
    azimuth_rad::T
end

"""
    RelaxationModel

Non-thermal post-adsorption relaxation treatment from Clements et al.
(2018): `alpha` corresponds to the fraction of initial adsorption
energy retained, and `beta` to the fraction retained after each
non-thermal hop.
"""
struct RelaxationModel{T<:Real}
    alpha::T
    beta::T
end

"""
    OutputSchedule

Recording policy for simulation snapshots. Recording can be triggered by
event stride, explicit times, or depletion fractions.
"""
struct OutputSchedule{T<:Real}
    every_n_events::Int
    times_s::Vector{T}
    depletion_fractions::Vector{T}
end

function OutputSchedule(;
    every_n_events::Int = 0,
    times_s::AbstractVector{<:Real} = Float64[],
    depletion_fractions::AbstractVector{<:Real} = Float64[],
)
    T = promote_type(Float64, eltype(times_s), eltype(depletion_fractions))
    OutputSchedule{T}(every_n_events, collect(T, times_s), collect(T, depletion_fractions))
end

"""
    GasReservoir

Gas-phase state for a single representative grain. When
`representative_volume_cm3` is `nothing`, gas densities are treated as
constant. Otherwise the gas abundances deplete as adsorption removes
particles and increase again on desorption/re-accretion to the gas.
"""
mutable struct GasReservoir{T<:Real}
    number_densities_cm3::Dict{Symbol,T}
    remaining_counts::Dict{Symbol,Int}
    initial_counts::Dict{Symbol,Int}
    representative_volume_cm3::Union{Nothing,T}
    fixed_species::Set{Symbol}
    excluded_adsorption::Set{Symbol}
    sticking_coefficients::Dict{Symbol,T}
    tracked_depletion_species::Set{Symbol}
end

"""
    Particle

Explicit particle representation for both mobile adsorbates and fixed
grain/substrate atoms. Positions are stored as `SVector`s for cheap
small-vector operations.
"""
mutable struct Particle{T<:Real}
    id::Int
    species::Symbol
    position::SVector{3,T}
    radius_A::T
    fixed::Bool
end

"""
    DiffusionPath

One geometrically identified saddle-point hop route together with the
 associated barrier. `allowed_sign` stores the rotation direction that
 leads away from the already-bound neighbours in the Garrod (2013a)
 saddle-plane construction.
"""
struct DiffusionPath{T<:Real}
    saddle_pair::NTuple{2,Int}
    barrier_K::T
    allowed_sign::Int
end

@enum EventKind Adsorption Desorption Diffusion ReactionEvent

"""
    Event

One Gillespie event candidate.
"""
struct Event{T<:Real}
    kind::EventKind
    rate_s::T
    particle::Int
    partner::Int
    path::Union{Nothing,DiffusionPath{T}}
    species::Union{Nothing,Symbol}
    reaction_index::Int
end

"""
    Snapshot

Recorded state of a simulation, including composition and optional
structural diagnostics.
"""
struct Snapshot{T<:Real}
    time_s::T
    event_index::Int
    depletion_fraction::T
    species_counts::Dict{Symbol,Int}
    free_species_counts::Dict{Symbol,Int}
    density_g_cm3::Union{Missing,T}
    total_void_fraction::Union{Missing,T}
    enclosed_void_fraction::Union{Missing,T}
end

"""
    PorosityMetrics

Simple voxel-based porosity diagnostics. `enclosed_void_fraction`
corresponds to the closed-void porosity that is most relevant to the
sealed pores discussed in Christianson & Garrod (2021).
"""
struct PorosityMetrics{T<:Real}
    total_void_fraction::T
    accessible_void_fraction::T
    enclosed_void_fraction::T
end

struct SimulationConfig{T<:Real}
    species::Dict{Symbol,SpeciesDef{T}}
    network::ReactionNetwork{T}
    pairpotentials::PairPotentialSet{T}
    deposition::AbstractDepositionModel{T}
    temperature_K::T
    gas_temperature_K::T
    boundary::AbstractBoundary
    binding_mode::Symbol
    site_density_cm2::T
    optimize_tol_A::T
    optimize_maxiter::Int
    record::OutputSchedule{T}
    end_time_s::T
    max_events::Int
    stop_after_successful_adsorptions::Dict{Symbol,Int}
    stop_depletion_fraction::T
    relaxation::Union{Nothing,RelaxationModel{T}}
    record_density::Bool
    record_porosity::Bool
end

function SimulationConfig(;
    species::Dict{Symbol,SpeciesDef{T}},
    network::ReactionNetwork{T},
    pairpotentials::PairPotentialSet{T},
    deposition::AbstractDepositionModel{T},
    temperature_K::Real,
    gas_temperature_K::Real,
    boundary::AbstractBoundary = NoBoundary(),
    binding_mode::Symbol = :cutoff_potential,
    site_density_cm2::Real = N_SURFACE_CM2,
    optimize_tol_A::Real = 5.0e-3,
    optimize_maxiter::Int = 200,
    record::OutputSchedule{T} = OutputSchedule(times_s = T[]),
    end_time_s::Real = Inf,
    max_events::Int = typemax(Int),
    stop_after_successful_adsorptions::Dict{Symbol,Int} = Dict{Symbol,Int}(),
    stop_depletion_fraction::Real = Inf,
    relaxation::Union{Nothing,RelaxationModel{T}} = nothing,
    record_density::Bool = true,
    record_porosity::Bool = false,
) where {T<:Real}
    SimulationConfig{T}(
        species,
        network,
        pairpotentials,
        deposition,
        T(temperature_K),
        T(gas_temperature_K),
        boundary,
        binding_mode,
        T(site_density_cm2),
        T(optimize_tol_A),
        optimize_maxiter,
        record,
        T(end_time_s),
        max_events,
        copy(stop_after_successful_adsorptions),
        T(stop_depletion_fraction),
        relaxation,
        record_density,
        record_porosity,
    )
end

mutable struct SimulationState{T<:Real}
    particles::Vector{Particle{T}}
    gas::GasReservoir{T}
    time_s::T
    event_index::Int
    next_particle_id::Int
    rng::MersenneTwister
    snapshots::Vector{Snapshot{T}}
    next_time_index::Int
    next_depletion_index::Int
    deposition_successes::Dict{Symbol,Int}
end

mutable struct Simulation{T<:Real}
    config::SimulationConfig{T}
    state::SimulationState{T}
end
