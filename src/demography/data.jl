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
