
"""
    StateLayout(nepi, ncum, nages)

State-vector layout for an age-structured model.

- `nepi`: number of living epidemiological compartments per age
- `ncum`: number of cumulative event counters per age
- `nages`: number of age classes

Within each age, the living compartments appear first,
followed by the cumulative counters.

State vectors are ordered by age, with compartments varying
fastest. For example:

    age 1: [living..., counters...]
    age 2: [living..., counters...]
    ...

Counter variables record accumulated events. They do not
contribute to the living population.
"""
struct StateLayout
    nepi::Int
    ncum::Int
    nages::Int

    function StateLayout(nepi, ncum, nages)
        nepi > 0 ||
            throw(ArgumentError("nepi must be positive"))

        ncum >= 0 ||
            throw(ArgumentError("ncum must be nonnegative"))

        nages > 0 ||
            throw(ArgumentError("nages must be positive"))

        new(nepi, ncum, nages)
    end
end


"""
Number of state variables per age.
"""
@inline nstates(layout::StateLayout) =
    layout.nepi + layout.ncum


"""
Total state-vector dimension.
"""
@inline state_dimension(layout::StateLayout) =
    nstates(layout) * layout.nages


"""
    state_index(layout, age, compartment)

Return the linear index for the specified age and compartment.

Both indices are one-based. This is a low-level indexing
utility; callers must supply valid indices.
"""
@inline state_index(
    layout::StateLayout,
    age::Int,
    compartment::Int,
) = (age - 1) * nstates(layout) + compartment


"""
    TBWorkspace{T}

Reusable age-indexed arrays for force-of-infection calculations.
The numerical type T may be Float64, BigFloat, or an AD number type.
"""
struct TBWorkspace{T<:Real}
    foi::Vector{T}
    infectious_prevalence::Vector{T}
end

function TBWorkspace(
    ::Type{T},
    nages::Integer,
) where {T<:Real}
    nages > 0 ||
        throw(ArgumentError("nages must be positive"))

    return TBWorkspace{T}(
        zeros(T, nages),
        zeros(T, nages),
    )
end

# Preserve existing usage.
TBWorkspace(nages::Integer) =
    TBWorkspace(Float64, nages)


"""
    SimulationContext

Container for the model, its parameters, demography
and numerical workspace.
"""
struct SimulationContext{
    M,
    P,
    D,
    W<:TBWorkspace,
}
    model::M
    params::P
    demography::D
    workspace::W
end


"""
    normalise_model_contacts(contact)

Return a validated contact matrix normalised so that
its mean row sum equals one.

No reciprocity correction is performed here.
"""
function normalise_model_contacts(
    contact::AbstractMatrix{<:Real},
)
    n = size(contact, 1)

    n > 0 && size(contact, 2) == n ||
        throw(DimensionMismatch(
            "Contact matrix must be nonempty and square"
        ))

    all(x -> isfinite(x) && x >= 0, contact) ||
        throw(ArgumentError(
            "Contact matrix must be finite and nonnegative"
        ))

    C = Matrix{Float64}(contact)
    mean_contacts = sum(C) / n

    mean_contacts > 0 ||
        throw(ArgumentError(
            "Contact matrix has zero total contacts"
        ))

    return C ./ mean_contacts
end

"""
    adult_infectiousness(nages; minimum_age=15)

Age-specific infectiousness weights, with zero
contribution from children below minimum_age.
"""
function adult_infectiousness(
    nages::Integer;
    minimum_age::Integer=15,
)
    nages > 0 ||
        throw(ArgumentError("nages must be positive"))

    minimum_age >= 0 ||
        throw(ArgumentError(
            "minimum_age must be nonnegative"
        ))

    return Float64[
        age < minimum_age ? 0.0 : 1.0
        for age in 0:(nages-1)
    ]
end
