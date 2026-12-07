
"""
Saved solution indices for annual event extraction.

For year y:
- start_index refers to y⁺
- end_index refers to (y+1)⁻
"""
struct AnnualWindows
    years::Vector{Int}
    start_indices::Vector{Int}
    end_indices::Vector{Int}
end

function annual_windows(sol; years)
    raw_years = collect(years)

    all(y -> y isa Integer, raw_years) ||
        throw(ArgumentError("Years must be integers"))

    yy = Int.(raw_years)

    length(unique(yy)) == length(yy) ||
        throw(ArgumentError("Duplicate years"))

    length(sol.t) == length(sol.u) ||
        throw(DimensionMismatch(
            "Solution times and states differ in length"
        ))

    isempty(sol.t) &&
        throw(ArgumentError("Solution contains no saved states"))

    tol = 1e-7
    starts = Int[]
    ends = Int[]

    for y in yy

        si = findall(t -> abs(t - y) <= tol, sol.t)
        ei = findall(t -> abs(t - (y + 1)) <= tol, sol.t)

        isempty(si) &&
            throw(ArgumentError("Missing start of year $y"))

        isempty(ei) &&
            throw(ArgumentError("Missing end of year $y"))

        if y > first(sol.t) + tol && length(si) < 2
            throw(ArgumentError(
                "Missing demographic boundary pair at $y"
            ))
        end

        if y + 1 < last(sol.t) - tol && length(ei) < 2
            throw(ArgumentError(
                "Missing demographic boundary pair at $(y+1)"
            ))
        end

        push!(starts, last(si))
        push!(ends, first(ei))
    end

    return AnnualWindows(yy, starts, ends)
end


"""
Extract annual increments of a cumulative event counter.

A small negative increment caused by numerical error is
permitted, but is not clipped. Larger decreases are rejected.

This avoids introducing a nondifferentiable max operation
into the inference-facing extraction.
"""
function annual_events(
    sol,
    layout::StateLayout,
    counter::Integer,
    windows::AnnualWindows,
)
    layout.nepi < counter <= nstates(layout) ||
        throw(ArgumentError("Invalid cumulative counter"))

    expected_length = state_dimension(layout)

    all(u -> length(u) == expected_length, sol.u) ||
        throw(DimensionMismatch(
            "Solution state dimensions do not match layout"
        ))

    T = eltype(first(sol.u))

    out = Matrix{T}(
        undef,
        layout.nages,
        length(windows.years),
    )

    for j in eachindex(windows.years)
        before = sol.u[windows.start_indices[j]]
        after = sol.u[windows.end_indices[j]]

        for a in 1:layout.nages
            i = state_index(layout, a, Int(counter))
            diff = after[i] - before[i]

            isfinite(diff) ||
                throw(ArgumentError(
                    "Nonfinite event increment"
                ))

            tolerance = 1e-8 * max(
                one(diff),
                abs(before[i]),
                abs(after[i]),
            )

            diff >= -tolerance ||
                throw(ArgumentError(
                    "Cumulative counter decreased"
                ))

            out[a, j] = diff
        end
    end

    return out
end


function annual_events(
    sol,
    layout::StateLayout,
    counter::Integer;
    years,
)
    windows = annual_windows(sol; years)
    return annual_events(sol, layout, counter, windows)
end


annual_events(
    sol,
    model,
    counter::Integer;
    years,
) = annual_events(
    sol, state_layout(model), counter; years
)


"""
Aggregate single-year age outputs into age groups.

Input and output have dimensions age × time.
The input numerical type is preserved.
"""
function aggregate_age_groups(
    values::AbstractMatrix{T},
    age_breaks::AbstractVector,
) where {T<:Real}
    nages, ntimes = size(values)
    breaks = collect(age_breaks)

    length(breaks) >= 2 ||
        throw(ArgumentError("At least two breaks required"))

    all(x -> x isa Integer, breaks) ||
        throw(ArgumentError("Age breaks must be integers"))

    first(breaks) == 0 ||
        throw(ArgumentError("First age break must be zero"))

    last(breaks) == nages ||
        throw(ArgumentError(
            "Last age break must equal number of ages"
        ))

    all(diff(breaks) .> 0) ||
        throw(ArgumentError(
            "Age breaks must be strictly increasing"
        ))

    result = zeros(T, length(breaks) - 1, ntimes)

    for g in 1:(length(breaks)-1)
        for a in (breaks[g]+1):breaks[g+1]
            for t in 1:ntimes
                result[g, t] += values[a, t]
            end
        end
    end

    return result
end


mutable struct OutputExtraction{S,L}
    solution::S
    layout::L
    windows::AnnualWindows
    counter_cache::Dict{Int,Any}
end

function OutputExtraction(
    solution,
    model;
    years,
)
    return OutputExtraction(
        solution,
        state_layout(model),
        annual_windows(solution; years),
        Dict{Int,Any}(),
    )
end

function counter_output(
    extraction::OutputExtraction,
    counter::Integer,
)
    return get!(extraction.counter_cache, Int(counter)) do
        annual_events(
            extraction.solution,
            extraction.layout,
            counter,
            extraction.windows,
        )
    end
end


"""
Extract the sum of specified living compartments at the
post-demographic state of each requested calendar year.

Results have dimensions age × year.
"""
function stock_output(
    extraction::OutputExtraction,
    compartments,
)
    layout = extraction.layout
    sol = extraction.solution

    all(c -> 1 <= c <= layout.nepi, compartments) ||
        throw(ArgumentError(
            "Stock output requires living compartments"
        ))

    T = eltype(first(sol.u))
    years = extraction.windows.years

    result = zeros(T, layout.nages, length(years))

    for (j, i) in enumerate(extraction.windows.start_indices)
        u = sol.u[i]

        for a in 1:layout.nages
            for c in compartments
                result[a, j] +=
                    u[state_index(layout, a, c)]
            end
        end
    end

    return result
end


"""
    model_output(model, solution, variable; years,
                 age_breaks=nothing)

Extract one epidemiological output.

Model-specific methods dispatch on Val(variable).
"""
function model_output(
    model,
    solution,
    variable::Symbol;
    years,
    age_breaks=nothing,
)
    extraction = OutputExtraction(
        solution, model; years
    )

    values = model_output(
        model, extraction, Val(variable)
    )

    return isnothing(age_breaks) ?
           values :
           aggregate_age_groups(values, age_breaks)
end


"""
    model_outputs(model, solution; variables, years,
                  age_breaks=nothing)

Extract only requested outputs.

Returns a NamedTuple containing metadata and one matrix
for each requested variable.
"""
function model_outputs(
    model,
    solution;
    variables::Tuple=default_output_variables(model),
    years,
    age_breaks=nothing,
)
    isempty(variables) &&
        throw(ArgumentError("No outputs requested"))

    all(v -> v isa Symbol, variables) ||
        throw(ArgumentError("Output names must be Symbols"))

    length(unique(variables)) == length(variables) ||
        throw(ArgumentError("Duplicate output names"))

    extraction = OutputExtraction(
        solution, model; years
    )

    group(values) = isnothing(age_breaks) ?
                    values :
                    aggregate_age_groups(values, age_breaks)

    outputs = NamedTuple{
        variables
    }(
        map(variables) do variable
            group(model_output(
                model,
                extraction,
                Val(variable),
            ))
        end
    )

    return merge(
        (
            years=extraction.windows.years,
            age_breaks=isnothing(age_breaks) ?
                       collect(0:extraction.layout.nages) :
                       collect(age_breaks),
        ),
        outputs,
    )
end


function model_output(
    model,
    extraction::OutputExtraction,
    ::Val{V},
) where {V}
    throw(ArgumentError(
        "Output $V is not defined for $(typeof(model))"
    ))
end


default_output_variables(::DoddExtendedTBModel) = (
    :incidence,
    :notifications,
    :mortality,
    :primary_infections,
    :reinfections,
    :fast_progression,
    :slow_progression,
    :relapse,
    :treatment_completion,
    :self_cure,
    :untreated_mortality,
    :treatment_mortality,
    :new_notifications,
    :recurrent_notifications,
    :pulmonary_notifications,
    :extrapulmonary_notifications,
    :smear_positive_notifications,
    :smear_negative_notifications,
    :new_smear_positive,
    :new_smear_negative,
    :new_extrapulmonary,
    :recurrent_smear_positive,
    :recurrent_smear_negative,
    :recurrent_extrapulmonary,
    :incidence_sp,
    :incidence_sn,
    :incidence_ep,
    :untreated_mortality_sp,
    :untreated_mortality_sn,
    :untreated_mortality_ep,
    :self_cure_sp,
    :self_cure_sn,
    :self_cure_ep,
)

# Directly observed event counters.
const DODD_EXTENDED_COUNTERS = (
    primary_infections=DE.CumPrimaryInfections,
    reinfections=DE.CumReinfections,
    fast_progression=DE.CumFastProgression,
    slow_progression=DE.CumSlowProgression,
    relapse=DE.CumRelapse,
    treatment_completion=DE.CumTreatmentCompletion,
    self_cure=DE.CumSelfCure,
    untreated_mortality=DE.CumUntreatedTBDeaths,
    treatment_mortality=DE.CumTreatmentTBDeaths,
    new_smear_positive=DE.CumNewSP,
    new_smear_negative=DE.CumNewSN,
    new_extrapulmonary=DE.CumNewEP,
    recurrent_smear_positive=DE.CumRecurrentSP,
    recurrent_smear_negative=DE.CumRecurrentSN,
    recurrent_extrapulmonary=DE.CumRecurrentEP,
    incidence_sp=DE.CumIncidenceSP,
    incidence_sn=DE.CumIncidenceSN,
    incidence_ep=DE.CumIncidenceEP,
    untreated_mortality_sp=DE.CumUntreatedDeathsSP,
    untreated_mortality_sn=DE.CumUntreatedDeathsSN,
    untreated_mortality_ep=DE.CumUntreatedDeathsEP,
    self_cure_sp=DE.CumSelfCureSP,
    self_cure_sn=DE.CumSelfCureSN,
    self_cure_ep=DE.CumSelfCureEP,
)

function model_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{V},
) where {V}
    if haskey(DODD_EXTENDED_COUNTERS, V)
        return counter_output(
            ex,
            getproperty(DODD_EXTENDED_COUNTERS, V),
        )
    end

    return extended_combined_output(
        model, ex, Val(V)
    )
end


function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:incidence},
)
    return counter_output(ex, DE.CumFastProgression) .+
        counter_output(ex, DE.CumSlowProgression) .+
        counter_output(ex, DE.CumRelapse)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:notifications},
)
    return counter_output(
        ex, DE.CumTreatmentInitiation
    )
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:mortality},
)
    return counter_output(ex, DE.CumUntreatedTBDeaths) .+
        counter_output(ex, DE.CumTreatmentTBDeaths)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:new_notifications},
)
    return counter_output(ex, DE.CumNewSP) .+
        counter_output(ex, DE.CumNewSN) .+
        counter_output(ex, DE.CumNewEP)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:recurrent_notifications},
)
    return counter_output(ex, DE.CumRecurrentSP) .+
        counter_output(ex, DE.CumRecurrentSN) .+
        counter_output(ex, DE.CumRecurrentEP)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:pulmonary_notifications},
)
    return counter_output(ex, DE.CumNewSP) .+
        counter_output(ex, DE.CumNewSN) .+
        counter_output(ex, DE.CumRecurrentSP) .+
        counter_output(ex, DE.CumRecurrentSN)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:extrapulmonary_notifications},
)
    return counter_output(ex, DE.CumNewEP) .+
        counter_output(ex, DE.CumRecurrentEP)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:smear_positive_notifications},
)
    return counter_output(ex, DE.CumNewSP) .+
        counter_output(ex, DE.CumRecurrentSP)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:smear_negative_notifications},
)
    return counter_output(ex, DE.CumNewSN) .+
        counter_output(ex, DE.CumRecurrentSN)
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:active_prevalence},
)
    return extended_combined_output(
        model, ex, Val(:untreated_active_prevalence)
    )
end

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{V},
) where {V}
    throw(ArgumentError(
        "Unsupported DoddExtended output: $V"
    ))
end


# ------------------------------------------------------------
# Direct epidemiological events
# ------------------------------------------------------------

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:disease_onsets},
)
    return counter_output(ex, DE.CumFastProgression) .+
        counter_output(ex, DE.CumSlowProgression) .+
        counter_output(ex, DE.CumRelapse)
end


function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:treatment_initiations},
)
    return counter_output(ex, DE.CumTreatmentInitiation)
end


function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:tb_deaths},
)
    return counter_output(ex, DE.CumUntreatedTBDeaths) .+
        counter_output(ex, DE.CumTreatmentTBDeaths)
end


function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:treatment_deaths},
)
    return counter_output(ex, DE.CumTreatmentTBDeaths)
end


# ------------------------------------------------------------
# Epidemiological stocks
# ------------------------------------------------------------

function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:untreated_active_prevalence},
)
    return stock_output(ex, DE.I0SP:DE.I1EP)
end


function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:latent_prevalence},
)
    return stock_output(
        ex,
        (DE.E0, DE.E1, DE.L0, DE.L1),
    )
end


function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:treatment_prevalence},
)
    return stock_output(ex, (DE.T,))
end

# Total living population, including treatment and recovery.
function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:population},
)
    return stock_output(ex, DE.S:DE.R)
end

# Early latent infection, both treatment-history classes.
function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:early_latent_prevalence},
)
    return stock_output(ex, (DE.E0, DE.E1))
end

# Late latent infection, both treatment-history classes.
function extended_combined_output(
    model::DoddExtendedTBModel,
    ex::OutputExtraction,
    ::Val{:late_latent_prevalence},
)
    return stock_output(ex, (DE.L0, DE.L1))
end

using Statistics: quantile

"""
    summarise_ensemble(
        result;
        variables=(:incidence, :notifications, :mortality),
        probabilities=[0.025, 0.25, 0.5, 0.75, 0.975],
    )

Compute pointwise quantiles across successful ensemble simulations.

For each variable, returns an array with dimensions:

    age group × year × quantile

Failed simulations are excluded from quantile calculations
but included in the reported simulation counts.

All successful outputs must share the same years, age groups,
and array dimensions.
"""
function summarise_ensemble(
    result;
    variables::Tuple=(
        :incidence,
        :notifications,
        :mortality,
    ),
    probabilities::AbstractVector{<:Real}=[
        0.025, 0.25, 0.5, 0.75, 0.975
    ],
)
    # --------------------------------------------------------
    # Validate inputs
    # --------------------------------------------------------

    probs = Float64.(probabilities)

    isempty(probs) &&
        throw(ArgumentError("No quantile probabilities supplied"))

    all(p -> isfinite(p) && 0 <= p <= 1, probs) ||
        throw(ArgumentError(
            "Quantile probabilities must lie in [0, 1]"
        ))

    issorted(probs) ||
        throw(ArgumentError(
            "Quantile probabilities must be sorted"
        ))

    isempty(variables) &&
        throw(ArgumentError("No output variables requested"))

    all(v -> v isa Symbol, variables) ||
        throw(ArgumentError("Output variables must be Symbols"))

    length(unique(variables)) == length(variables) ||
        throw(ArgumentError("Output variables must be unique"))

    n_draws = length(result.draws)

    length(result.outputs) == n_draws ||
        throw(DimensionMismatch(
            "Number of outputs does not match number of draws"
        ))

    # --------------------------------------------------------
    # Identify successful simulations
    # --------------------------------------------------------

    successful = [
        out for out in result.outputs
                if !isnothing(out)
    ]

    n_success = length(successful)
    n_failed = n_draws - n_success

    n_success > 0 ||
        throw(ArgumentError(
            "Cannot summarise an ensemble with no successful simulations"
        ))

    reference = first(successful)

    years = collect(reference.years)
    age_breaks = collect(reference.age_breaks)

    # --------------------------------------------------------
    # Validate output consistency
    # --------------------------------------------------------

    for out in successful

        out.years == years ||
            throw(ArgumentError(
                "Inconsistent output years across simulations"
            ))

        out.age_breaks == age_breaks ||
            throw(ArgumentError(
                "Inconsistent age groups across simulations"
            ))

    end


    # --------------------------------------------------------
    # Compute age-specific and national quantiles
    # --------------------------------------------------------

    summaries = map(variables) do variable

        hasproperty(reference, variable) ||
            throw(ArgumentError(
                "Output variable $variable does not exist"
            ))

        reference_values = getproperty(reference, variable)

        reference_values isa AbstractMatrix ||
            throw(ArgumentError(
                "$variable must be an age × year matrix"
            ))

        nages, nyears = size(reference_values)

        nyears == length(years) ||
            throw(DimensionMismatch(
                "$variable has inconsistent year dimensions"
            ))

        nages == length(age_breaks) - 1 ||
            throw(DimensionMismatch(
                "$variable has inconsistent age dimensions"
            ))

        for out in successful

            hasproperty(out, variable) ||
                throw(ArgumentError(
                    "Missing $variable in an ensemble output"
                ))

            values = getproperty(out, variable)

            size(values) == (nages, nyears) ||
                throw(DimensionMismatch(
                    "Inconsistent dimensions for $variable"
                ))

            all(isfinite, values) ||
                throw(ArgumentError(
                    "Nonfinite values found in $variable"
                ))
        end

        # Age × year × quantile
        age_summary = Array{Float64}(
            undef, nages, nyears, length(probs)
        )

        # Year × quantile
        total_summary = Matrix{Float64}(
            undef, nyears, length(probs)
        )

        samples = Vector{Float64}(undef, n_success)
        totals = Vector{Float64}(undef, n_success)

        for j in 1:nyears

            # National totals: sum ages within each simulation
            # BEFORE computing ensemble quantiles.
            for (k, out) in enumerate(successful)
                values = getproperty(out, variable)
                totals[k] = sum(@view values[:, j])
            end

            total_summary[j, :] .= quantile(totals, probs)

            # Age-specific quantiles
            for a in 1:nages

                for (k, out) in enumerate(successful)
                    samples[k] =
                        getproperty(out, variable)[a, j]
                end

                age_summary[a, j, :] .= quantile(samples, probs)
            end
        end

        return (
            ages=age_summary,
            totals=total_summary,
        )
    end

    output_summary = NamedTuple{variables}(
        map(x -> x.ages, summaries)
    )

    total_summary = NamedTuple{variables}(
        map(x -> x.totals, summaries)
    )

    return (
        years=years,
        age_breaks=age_breaks,
        probabilities=probs,
        n_draws=n_draws,
        n_success=n_success,
        n_failed=n_failed,
        failure_rate=n_failed / n_draws,
        outputs=output_summary,
        totals=total_summary,
    )
end
