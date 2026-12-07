abstract type AbstractDemography end

"""
Demographic inputs for Kiribati.

Rows of population, fertility and mortality matrices correspond
to single-year ages. Columns correspond to calendar years.

The processed input loader reads population and migration in persons and
converts them to thousands for storage here. Accessors return individuals.
"""
struct DemographicData
    population::Matrix{Float64}
    fertility::Matrix{Float64}
    mortality::Matrix{Float64}
    migration::Vector{Float64}

    first_year::Int
    last_year::Int
    first_fertility_age::Int
    female_fraction::Float64
end


# ------------------------------------------------------------
# Year indexing
# ------------------------------------------------------------

@inline function demographic_year_index(
    data::DemographicData,
    year::Real,
)
    isfinite(year) ||
        throw(ArgumentError("Year must be finite"))

    y = clamp(
        floor(Int, year),
        data.first_year,
        data.last_year,
    )

    return y - data.first_year + 1
end


# ------------------------------------------------------------
# Population
# ------------------------------------------------------------

"""
    get_population(data, year; nages=96)

Return population by model age class.

The final age class contains everyone aged nages-1 or older.
"""
function get_population(
    data::DemographicData,
    year::Real;
    nages::Int = 96,
)
    2 <= nages <= size(data.population, 1) ||
        throw(ArgumentError("Invalid number of age classes"))

    col = demographic_year_index(data, year)

    result = Vector{Float64}(undef, nages)

    @views result[1:end-1] .=
        1000 .* data.population[1:nages-1, col]

    result[end] =
        1000 * sum(@view data.population[nages:end, col])

    return result
end


# ------------------------------------------------------------
# Fertility
# ------------------------------------------------------------

@inline function fertility_rate(
    data::DemographicData,
    age::Int,
    year::Real,
)
    row = age - data.first_fertility_age + 1

    1 <= row <= size(data.fertility, 1) ||
        return 0.0

    col = demographic_year_index(data, year)

    return data.female_fraction * data.fertility[row, col]
end


# ------------------------------------------------------------
# Background mortality
# ------------------------------------------------------------

@inline function mortality_rate(
    data::DemographicData,
    age::Int,
    year::Real,
)
    age >= 0 ||
        throw(ArgumentError("Age must be nonnegative"))

    row = min(age + 1, size(data.mortality, 1))
    col = demographic_year_index(data, year)

    return data.mortality[row, col]
end


# ------------------------------------------------------------
# Net migration
# ------------------------------------------------------------

@inline function migration_flow(
    data::DemographicData,
    year::Real,
)
    col = demographic_year_index(data, year)

    return 1000 * data.migration[col]
end


module ProcessedData

using CSV
using DataFrames
import ..TBKiribatiJulia: DemographicData

export load_surveillance, load_estimates,
    load_demography, load_demographic_data, load_contacts

const DEFAULT_ROOT = normpath(
    joinpath(@__DIR__, "..", "..")
)

const SURVEILLANCE = Dict(
    :notifications_total => "tb_notifications_total",
    :notifications_by_age => "tb_notifications_by_age",
    :notifications_by_site => "tb_notifications_by_site",
    :recurrent => "tb_recurrent_notifications",
    :treatment_outcomes => "tb_treatment_outcomes",
    :treatment_main => "tb_treatment_outcomes_main",
    :treatment_age_sex => "tb_treatment_outcomes_age_sex",
    :historical_presentation => "tb_historical_new_notifications_by_age_and_type",
    :historical_site_age => "tb_new_notifications_by_site_age_2007_2012",
    :historical_pulmonary_fraction => "tb_pulmonary_fraction_by_age_2007_2012",
)

const ESTIMATES = Dict(
    :burden_national => "tb_burden_national",
    :incidence_age_sex => "tb_incidence_age_sex",
    :preventive_treatment => "tb_preventive_treatment",
)

const DEMOGRAPHY = Dict(
    :population => "population",
    :fertility => "fertility",
    :mortality => "mortality",
    :migration => "migration",
    :vital_totals => "vital_totals",
    :population_totals => "population_totals",
    :fertility_checks => "fertility_checks",
)

function read_processed(
    category::AbstractString,
    dataset::Symbol,
    registry::Dict;
    root::AbstractString=DEFAULT_ROOT,
    years=nothing,
)
    haskey(registry, dataset) ||
        throw(ArgumentError(
            "Unknown dataset $dataset. Available: " *
                join(sort!(collect(keys(registry))), ", ")
        ))

    path = joinpath(
        root, "data", "processed",
        category, registry[dataset] * ".csv"
    )

    isfile(path) ||
        throw(ArgumentError("Dataset not found: $path"))

    df = CSV.read(path, DataFrame)

    if !isnothing(years)
        :year in propertynames(df) ||
            throw(ArgumentError(
                "Dataset $dataset has no year column"
            ))

        selected = Set(Int.(collect(years)))
        filter!(:year => in(selected), df)
    end

    return df
end

"""
    load_surveillance(dataset; years=nothing, root=DEFAULT_ROOT)

Load reported WHO 2026 surveillance observations.
"""
function load_surveillance(
    dataset::Symbol;
    years=nothing,
    root::AbstractString=DEFAULT_ROOT,
)
    return read_processed(
        "surveillance", dataset, SURVEILLANCE;
        years, root
    )
end

"""
    load_estimates(dataset; years=nothing, root=DEFAULT_ROOT)

Load WHO-generated burden or preventive-treatment estimates.
"""
function load_estimates(
    dataset::Symbol;
    years=nothing,
    root::AbstractString=DEFAULT_ROOT,
)
    return read_processed(
        joinpath("surveillance", "estimates"),
        dataset, ESTIMATES;
        years, root
    )
end

"""
    load_demography(dataset; years=nothing, root=DEFAULT_ROOT)

Load processed WPP2024 demographic inputs.
Population is expressed in persons.
"""
function load_demography(
    dataset::Symbol;
    years=nothing,
    root::AbstractString=DEFAULT_ROOT,
)
    return read_processed(
        "demography", dataset, DEMOGRAPHY;
        years, root
    )
end

"""
    load_demographic_data(; root=DEFAULT_ROOT)

Construct the model's demographic inputs from the processed WPP2024 tables.
Processed population and migration are stored in persons; the existing
`DemographicData` contract stores both in thousands. Fertility and mortality
retain their processed rates.
"""
function load_demographic_data(; root::AbstractString=DEFAULT_ROOT)
    population = load_demography(:population; root)
    fertility = load_demography(:fertility; root)
    mortality = load_demography(:mortality; root)
    migration = load_demography(:migration; root)

    years = collect(1950:2100)
    function matrix(df, value, ages)
        sort!(df, [:year, :age])
        df.year == repeat(years; inner=length(ages)) ||
            throw(ArgumentError("Unexpected processed year ordering"))
        df.age == repeat(collect(ages); outer=length(years)) ||
            throw(ArgumentError("Unexpected processed age ordering"))
        return reshape(Float64.(df[!, value]), length(ages), length(years))
    end

    pop = matrix(population, :pop, 0:100) ./ 1000
    fert = matrix(fertility, :asfr, 10:54)
    mort = matrix(mortality, :mxB, 0:100)
    sort!(migration, :year)
    migration.year == years ||
        throw(ArgumentError("Unexpected processed migration years"))
    net_migration = Float64.(migration.migration) ./ 1000

    return DemographicData(
        pop, fert, mort, net_migration,
        first(years), last(years), 10, 0.485,
    )
end

"""
    load_contacts(; variant=:original, root=DEFAULT_ROOT)

Load an unnormalised Prem contact matrix.

Available variants:
- :original         96×96 original expanded matrix
- :reciprocal_2023  96×96 Kiribati-adjusted matrix

Rows represent recipient ages; columns represent source ages.
"""
function load_contacts(;
    variant::Symbol=:original,
    root::AbstractString=DEFAULT_ROOT,
)
    filename = if variant == :original
        "contact_matrix.csv"
    elseif variant == :reciprocal_2023
        "prem_reciprocal_2023_96.csv"
    else
        throw(ArgumentError(
            "Unknown contact variant: $variant"
        ))
    end

    path = joinpath(
        root, "data", "processed", "contacts", filename
    )

    isfile(path) ||
        throw(ArgumentError("Contact file not found: $path"))

    df = CSV.read(path, DataFrame)

    nrow(df) == 96 ||
        throw(DimensionMismatch("Expected 96 recipient ages"))

    df.recipient_age == collect(0:95) ||
        throw(ArgumentError("Invalid recipient age ordering"))

    expected = ["source_age_$a" for a in 0:95]

    names(df)[2:end] == expected ||
        throw(ArgumentError("Invalid source age ordering"))

    C = Matrix{Float64}(df[:, 2:end])

    all(x -> isfinite(x) && x >= 0, C) ||
        throw(ArgumentError("Invalid contact matrix"))

    return C
end

end # module ProcessedData

# src/demography/equilibrium.jl

"""
    EquilibriumDemography(data, reference_year; nages=96)

Maintain a fixed age-specific population corresponding to
the specified reference year.
"""
struct EquilibriumDemography <: AbstractDemography
    data::DemographicData
    reference_year::Int
    target_population::Vector{Float64}
end


function EquilibriumDemography(
    data::DemographicData,
    reference_year::Integer;
    nages::Int=96,
)
    target = get_population(
        data,
        reference_year;
        nages=nages,
    )

    return EquilibriumDemography(
        data,
        Int(reference_year),
        target,
    )
end


"""
Return the fixed reference population, irrespective of year.
"""
target_population(
    demography::EquilibriumDemography,
    year::Real,
) = demography.target_population


function get_population(
    demography::EquilibriumDemography,
    year::Real,
)
    return copy(demography.target_population)
end
# src/demography/projected.jl

"""
    ProjectedDemography(data; nages=96)

Follow the supplied annual age-specific population projections.
"""
struct ProjectedDemography <: AbstractDemography
    data::DemographicData
    nages::Int
end


function ProjectedDemography(
    data::DemographicData;
    nages::Int=96,
)
    2 <= nages <= size(data.population, 1) ||
        throw(ArgumentError("Invalid number of age classes"))

    return ProjectedDemography(data, nages)
end


"""
Return the projected population for the year following
the demographic update.
"""
function target_population(
    demography::ProjectedDemography,
    year::Real,
)
    return get_population(
        demography.data,
        year + 1;
        nages=demography.nages,
    )
end


function get_population(
    demography::ProjectedDemography,
    year::Real,
)
    return get_population(
        demography.data,
        year;
        nages=demography.nages,
    )
end

using CSV

"""
    CohortDemography(data; nages=96, ...)

Independent cohort-component demographic projection.

Annual population changes arise from:
- age-specific fertility;
- background mortality;
- cohort ageing;
- net migration.

No reconciliation to future WPP populations is performed.

WPP population data are used only for initialisation.
"""
struct CohortDemography <: AbstractDemography
    data::DemographicData
    nages::Int
    female_fraction::Float64
    migration_scheme::Symbol
    age_migration::Union{Nothing,Matrix{Float64}}
    migration_first_year::Int
end


function CohortDemography(
    data::DemographicData;
    nages::Int=96,
    female_fraction::Real=0.5,
    migration_scheme::Symbol=:proportional,
    age_migration::Union{Nothing,AbstractMatrix}=nothing,
    migration_first_year::Int=2024,
)
    2 <= nages <= size(data.population, 1) ||
        throw(ArgumentError("Invalid number of age classes"))

    0 <= female_fraction <= 1 ||
        throw(ArgumentError(
            "female_fraction must lie in [0, 1]"
        ))

    migration_scheme in (:proportional, :age) ||
        throw(ArgumentError(
            "migration_scheme must be :proportional or :age"
        ))

    if migration_scheme == :age
        isnothing(age_migration) &&
            throw(ArgumentError(
                "Age-specific migration data are required"
            ))

        size(age_migration, 1) ==
            size(data.population, 1) ||
            throw(DimensionMismatch(
                "Age migration must contain all source ages"
            ))

        size(age_migration, 2) > 0 ||
            throw(ArgumentError(
                "Age migration must contain at least one year"
            ))

        all(isfinite, age_migration) ||
            throw(ArgumentError(
                "Nonfinite age-specific migration"
            ))
    end

    return CohortDemography(
        data,
        nages,
        Float64(female_fraction),
        migration_scheme,
        isnothing(age_migration) ?
        nothing : Matrix{Float64}(age_migration),
        migration_first_year,
    )
end


"""
    load_age_migration(path; first_year=2024, last_year=2100)

Read the WPP `migration_age.csv` extract.

Required columns: year, age, mig

The source `mig` values are in thousands; the returned
matrix contains individuals.

Rows correspond to ages 0, 1, ..., 100.
Columns correspond to successive calendar years.
"""
function load_age_migration(
    path::AbstractString;
    first_year::Int=2024,
    last_year::Int=2100,
)
    first_year <= last_year ||
        throw(ArgumentError("Invalid year range"))

    table = CSV.File(path)
    required = (:year, :age, :mig)

    all(k -> k in propertynames(table), required) ||
        throw(ArgumentError(
            "Migration file requires year, age, mig"
        ))

    result = fill(
        NaN, 101, last_year - first_year + 1
    )

    for row in table
        y = Int(row.year)
        first_year <= y <= last_year || continue

        a = Int(row.age)
        0 <= a <= 100 ||
            throw(ArgumentError("Invalid migration age"))

        idx = (a + 1, y - first_year + 1)

        isnan(result[idx...]) ||
            throw(ArgumentError(
                "Duplicate migration year/age"
            ))

        result[idx...] = 1000 * Float64(row.mig)
    end

    all(isfinite, result) ||
        throw(ArgumentError(
            "Missing or nonfinite migration observations"
        ))

    return result
end


"""
WPP initial population at the requested year.

This method does not return an independently projected
future population. Future states are obtained by simulation.
"""
function get_population(
    demography::CohortDemography,
    year::Real,
)
    return get_population(
        demography.data,
        year;
        nages=demography.nages,
    )
end


"""
Return age-specific net migration for the transition
from `year` to `year + 1`.

Net migration is returned in individuals.
"""
function cohort_migration(
    demography::CohortDemography,
    year::Integer,
    starting_population::AbstractVector,
    aged_population::AbstractVector,
)
    nages = demography.nages

    length(starting_population) == nages ||
        throw(DimensionMismatch("Invalid starting population"))

    length(aged_population) == nages ||
        throw(DimensionMismatch("Invalid aged population"))

    destination_year = year + 1

    national = migration_flow(
        demography.data, destination_year
    )

    T = promote_type(
        eltype(starting_population),
        eltype(aged_population),
        Float64,
    )

    M = zeros(T, nages)

    if demography.migration_scheme == :proportional
        total = sum(aged_population)
        total > 0 ||
            throw(ArgumentError("Zero population"))

        M .= national .* aged_population ./ total

    else
        j = destination_year -
            demography.migration_first_year + 1

        1 <= j <= size(demography.age_migration, 2) ||
            throw(ArgumentError(
                "Age-specific migration unavailable for $destination_year"
            ))

        raw = @view demography.age_migration[:, j]

        M[1:(end-1)] .= raw[1:(nages-1)]
        M[end] = sum(@view raw[nages:end])

        # Match national migration totals while retaining
        # the age-specific profile.
        total = sum(starting_population)
        total > 0 ||
            throw(ArgumentError("Zero starting population"))

        M .+= (national - sum(M)) .*
            starting_population ./ total
    end

    return M
end


"""
    apply_demography!(u, model, demography::CohortDemography, year)

Independent annual demographic update from `year` to
`year + 1`, with no WPP population reconciliation.

Disease transitions are handled by the ODE between
demographic updates.

Cumulative counters are not modified.
"""
function apply_demography!(
    u::AbstractVector,
    model,
    demography::CohortDemography,
    year::Real;
    susceptible_compartment::Int=1,
)
    isinteger(year) ||
        throw(ArgumentError(
            "Cohort updates require integer calendar years"
        ))

    y = Int(year)
    data = demography.data
    destination_year = y + 1

    data.first_year <= y &&
        destination_year <= data.last_year ||
        throw(ArgumentError(
            "Demographic data unavailable for this transition"
        ))

    layout = state_layout(model)
    nages = layout.nages
    nepi = layout.nepi
    stride = nstates(layout)

    nages == demography.nages ||
        throw(DimensionMismatch(
            "Model and demography age dimensions differ"
        ))

    length(u) == nages * stride ||
        throw(DimensionMismatch(
            "Invalid state vector length"
        ))

    1 <= susceptible_compartment <= nepi ||
        throw(ArgumentError(
            "Invalid susceptible compartment"
        ))

    all(isfinite, u) ||
        throw(ArgumentError("Nonfinite state vector"))

    T = promote_type(eltype(u), Float64)

    # --------------------------------------------------
    # 1. Record starting populations
    # --------------------------------------------------

    starting = zeros(T, nages)
    updated = zeros(T, nages, nepi)

    for a in 1:nages
        b = (a - 1) * stride

        for c in 1:nepi
            value = u[b+c]

            value >= 0 ||
                throw(ArgumentError(
                    "Negative living population"
                ))

            starting[a] += value
        end
    end

    # --------------------------------------------------
    # 2. Mortality and cohort ageing
    # --------------------------------------------------

    for a in 1:nages
        survival = exp(
            -mortality_rate(data, a-1, destination_year)
        )

        destination = min(a+1, nages)
        b = (a-1) * stride

        for c in 1:nepi
            updated[destination, c] +=
                survival * u[b+c]
        end
    end

    aged = vec(sum(updated; dims=2))

    # --------------------------------------------------
    # 3. Determine net migration by age
    # --------------------------------------------------

    M = cohort_migration(
        demography, y, starting, aged
    )

    # Population after migration, before newborns.
    # This determines midyear fertility exposure.
    premirth = aged .+ M

    # --------------------------------------------------
    # 4. Births from midyear fertility exposure
    # --------------------------------------------------

    births = zero(T)

    for a in 1:nages
        age = a-1

        row = age - data.first_fertility_age + 1

        if 1 <= row <= size(data.fertility, 1)
            rate = data.fertility[
                row,
                demographic_year_index(
                    data, destination_year
                ),
            ]

            exposure = (starting[a] + premirth[a]) / 2

            exposure >= 0 ||
                throw(ArgumentError(
                    "Negative fertility exposure"
                ))

            births += demography.female_fraction *
                rate * exposure
        end
    end

    infant_survival = exp(
        -mortality_rate(data, 0, destination_year) / 2
    )

    updated[1, susceptible_compartment] +=
        births * infant_survival

    # --------------------------------------------------
    # 5. Apply migration to disease compartments
    # --------------------------------------------------

    for a in 1:nages
        migration = M[a]

        if migration >= 0
            # Incoming migrants enter susceptible.
            updated[a, susceptible_compartment] +=
                migration
        else
            # Emigrants are removed proportionally
            # from all living compartments.
            current = sum(@view updated[a, :])

            current >= -migration ||
                throw(ArgumentError(
                    "Emigration exceeds population at age $(a-1)"
                ))

            current > 0 ||
                throw(ArgumentError(
                    "Cannot remove migrants from empty age class"
                ))

            factor = (current + migration) / current

            for c in 1:nepi
                updated[a, c] *= factor
            end
        end
    end

    # --------------------------------------------------
    # 6. Write living states back
    # --------------------------------------------------

    for a in 1:nages
        b = (a-1) * stride

        for c in 1:nepi
            u[b+c] = updated[a, c]
        end
    end

    # Cumulative counters remain unchanged.
    return nothing
end


"""
    target_population(demography, year)

Return the age-specific population target after advancing
the demographic scenario from `year` to `year + 1`.
"""
function target_population end


"""
    age_and_survive!(updated, u, layout, data, year)

Apply background mortality and whole-cohort ageing.

The final age class is open-ended. Age zero is initially
empty and is subsequently populated during reconciliation.

Only living epidemiological compartments are processed.
"""
function age_and_survive!(
    updated::AbstractMatrix,
    u::AbstractVector,
    layout::StateLayout,
    data::DemographicData,
    year::Real,
)
    nages = layout.nages
    nepi = layout.nepi
    stride = nstates(layout)

    size(updated) == (nages, nepi) ||
        throw(DimensionMismatch(
            "Incorrect demographic workspace dimensions"
        ))

    length(u) == nages * stride ||
        throw(DimensionMismatch(
            "State vector length does not match layout"
        ))

    fill!(updated, zero(eltype(updated)))

    @inbounds for a in 1:nages
        survival = exp(
            -mortality_rate(data, a - 1, year)
        )

        destination = min(a + 1, nages)
        base = (a - 1) * stride

        for c in 1:nepi
            updated[destination, c] +=
                survival * u[base+c]
        end
    end

    return updated
end


"""
    reconcile_population!(updated, target;
                          susceptible_compartment=1)

Reconcile living populations to age-specific targets.

For each age:
- If the population is positive, scale every compartment
  by the same factor.
- If the population is zero, put the entire target
  population in the susceptible compartment.

This preserves within-age compartment proportions
whenever the pre-reconciliation population is positive.
"""
function reconcile_population!(
    updated::AbstractMatrix,
    target::AbstractVector;
    susceptible_compartment::Int=1,
)
    nages, nepi = size(updated)

    length(target) == nages ||
        throw(DimensionMismatch(
            "Target population has incorrect length"
        ))

    1 <= susceptible_compartment <= nepi ||
        throw(ArgumentError(
            "Invalid susceptible compartment"
        ))

    all(x -> isfinite(x) && x >= 0, updated) ||
        throw(ArgumentError(
            "Invalid epidemiological population"
        ))

    all(x -> isfinite(x) && x >= 0, target) ||
        throw(ArgumentError(
            "Invalid target population"
        ))

    T = eltype(updated)

    @inbounds for a in 1:nages
        current = zero(T)

        for c in 1:nepi
            current += updated[a, c]
        end

        desired = target[a]

        if current > zero(T)
            scale = desired / current

            for c in 1:nepi
                updated[a, c] *= scale
            end
        else
            for c in 1:nepi
                updated[a, c] = zero(T)
            end

            updated[a, susceptible_compartment] = desired
        end
    end

    return updated
end


"""
    apply_demography!(u, model, demography, year;
                      susceptible_compartment=1)

Apply the annual demographic update from `year`
to `year + 1`.

1. Background mortality.
2. Whole-cohort ageing.
3. Reconciliation to the scenario population.

Cumulative event counters remain unchanged.

Births and migration are not explicitly simulated;
their net demographic effects are represented through
population reconciliation.
"""
function apply_demography!(
    u::AbstractVector,
    model,
    demography::AbstractDemography,
    year::Real;
    susceptible_compartment::Int=1,
)
    layout = state_layout(model)

    nages = layout.nages
    nepi = layout.nepi
    stride = nstates(layout)

    length(u) == nages * stride ||
        throw(DimensionMismatch(
            "State vector length does not match model"
        ))

    1 <= susceptible_compartment <= nepi ||
        throw(ArgumentError(
            "Invalid susceptible compartment"
        ))

    all(isfinite, u) ||
        throw(ArgumentError(
            "State vector contains nonfinite values"
        ))

    @inbounds for a in 1:nages
        base = (a - 1) * stride

        for c in 1:nepi
            u[base+c] >= 0 ||
                throw(ArgumentError(
                    "Negative epidemiological population"
                ))
        end
    end

    target = target_population(demography, year)

    length(target) == nages ||
        throw(DimensionMismatch(
            "Target population does not match model ages"
        ))

    # Preserve differentiated state values in the
    # demographic workspace.
    T = promote_type(
        eltype(u),
        eltype(target),
        Float64,
    )

    updated = zeros(T, nages, nepi)

    age_and_survive!(
        updated,
        u,
        layout,
        demography.data,
        demographic_mortality_year(demography, year),
    )

    reconcile_population!(
        updated,
        target;
        susceptible_compartment,
    )

    # Write back living compartments only.
    @inbounds for a in 1:nages
        base = (a - 1) * stride

        for c in 1:nepi
            u[base+c] = updated[a, c]
        end
    end

    return nothing
end

"""
Reference year used for background mortality during an
annual demographic update.

Equilibrium demography freezes mortality at its reference
year. Projected demography uses the evolving calendar year.
"""
demographic_mortality_year(
    ::AbstractDemography,
    year::Real,
) = year

demographic_mortality_year(
    demography::EquilibriumDemography,
    year::Real,
) = demography.reference_year

struct GrowthOnlyDemography <: AbstractDemography
    data::DemographicData
    reference_year::Int
    age_distribution::Vector{Float64}
end

function GrowthOnlyDemography(
    data::DemographicData,
    reference_year::Integer;
    nages::Int=96,
)
    population = get_population(
        data, reference_year; nages
    )

    total = sum(population)

    total > 0 ||
        throw(ArgumentError("Reference population must be positive"))

    return GrowthOnlyDemography(
        data,
        Int(reference_year),
        population ./ total,
    )
end

function get_population(
    demography::GrowthOnlyDemography,
    year::Real,
)
    population = get_population(
        demography.data,
        year;
        nages=length(demography.age_distribution),
    )

    return sum(population) .* demography.age_distribution
end

function target_population(
    demography::GrowthOnlyDemography,
    year::Real,
)
    return get_population(demography, year + 1)
end

function demographic_mortality_year(
    demography::GrowthOnlyDemography,
    year::Real,
)
    return demography.reference_year
end