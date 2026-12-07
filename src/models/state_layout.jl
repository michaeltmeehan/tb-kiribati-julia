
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
