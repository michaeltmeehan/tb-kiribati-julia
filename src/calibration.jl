
using Distributions: logpdf, Normal, truncated
using SciMLBase: successful_retcode

"""
    CalibrationProblem(
        model,
        demography,
        observations;
        start_year,
        end_year,
        age_breaks,
        observation_model,
    )

Generic calibration configuration.

Model-specific simulation, parameter mapping and
output extraction are provided by model dispatch.
"""
struct CalibrationProblem{M,D,O,Q,P,S}
    model::M
    demography::D
    observations::O
    observation_model::Q
    prior::P
    simulation::S

    age_breaks::Vector{Int}
    start_year::Int
    end_year::Int

    treatment_deaths::Union{
        Nothing,TreatmentDeathObservation
    }

    recurrence::Union{
        Nothing,RecurrentTBObservation
    }

    site::Union{Nothing,SiteTBObservation}
end


function CalibrationProblem(
    model,
    demography::AbstractDemography,
    observations;
    start_year::Integer,
    end_year::Integer,
    treatment_deaths=nothing,
    recurrence=nothing,
    site=nothing,
    age_breaks,
    observation_model=NB2Observation(
        truncated(Normal(0, 0.3), 0, Inf)
    ),
    simulation_kwargs...,
)
    start_year < end_year ||
        throw(ArgumentError("Invalid simulation interval"))

    obs_data = collect(observations)

    isempty(obs_data) &&
        throw(ArgumentError("No observations supplied"))

    breaks = Int.(collect(age_breaks))
    layout = state_layout(model)

    length(breaks) >= 2 &&
        first(breaks) == 0 &&
        last(breaks) == layout.nages &&
        all(diff(breaks) .> 0) ||
        throw(ArgumentError(
            "Age breaks must strictly increase " *
                "from 0 to the final model age"
        ))

    ngroups = length(breaks) - 1
    years = [obs.year for obs in obs_data]

    length(unique(years)) == length(years) ||
        throw(ArgumentError(
            "Duplicate observation years"
        ))

    all(y -> start_year <= y < end_year, years) ||
        throw(ArgumentError(
            "Observation years outside simulation interval"
        ))

    for obs in obs_data
        n = length(obs.counts)

        n > 0 &&
            n == length(obs.groups) &&
            n == length(obs.labels) ||
            throw(DimensionMismatch(
                "Invalid observation dimensions"
            ))

        all(y -> y isa Integer && y >= 0, obs.counts) ||
            throw(ArgumentError(
                "Invalid notification counts"
            ))

        used = Set{Int}()

        for group in obs.groups
            isempty(group) &&
                throw(ArgumentError("Empty age group"))

            for g in group
                g isa Integer && 1 <= g <= ngroups ||
                    throw(ArgumentError(
                        "Invalid age group index"
                    ))

                g in used &&
                    throw(ArgumentError(
                        "Overlapping observed age groups " *
                            "in year $(obs.year)"
                    ))

                push!(used, g)
            end
        end
    end

    if !isnothing(recurrence)
        all(
            r -> start_year <= r.year < end_year,
            recurrence.rows,
        ) || throw(ArgumentError(
            "Recurrence year outside simulation interval"
        ))
    end

    if !isnothing(site)
        all(r -> start_year <= r.year < end_year, site.rows) ||
            throw(ArgumentError("Site year outside simulation interval"))
    end

    prior = merge(
        priors(model),
        observation_priors(observation_model),
    )

    simulation = prepare_simulation(
        model,
        demography;
        start_year,
        end_year,
        simulation_kwargs...,
    )

    return CalibrationProblem(
        model,
        demography,
        obs_data,
        observation_model,
        prior,
        simulation,
        breaks,
        Int(start_year),
        Int(end_year),
        treatment_deaths,
        recurrence,
        site,
    )
end


"""
    model_draw(problem, theta)

Extract epidemiological model parameters from the
full calibration parameter set.
"""
function model_draw(
    problem::CalibrationProblem,
    theta::NamedTuple,
)
    names = keys(priors(problem.model))

    all(name -> haskey(theta, name), names) ||
        throw(ArgumentError(
            "Missing epidemiological parameters"
        ))

    return NamedTuple{names}(
        Tuple(
            getproperty(theta, name)
            for name in names
        )
    )
end


calibration_diagnostic_variables(model::DoddExtendedTBModel) = (
    default_output_variables(model)...,
    :active_prevalence,
    :untreated_active_prevalence,
    :latent_prevalence,
    :treatment_prevalence,
    :disease_onsets,
    :treatment_initiations,
    :tb_deaths,
    :treatment_deaths,
)

"""
    predict(problem, theta; variables=:likelihood, years=nothing)

Simulate once and extract age-aggregated annual predictions.

`variables=:likelihood` extracts only likelihood-required outputs.
`variables=nothing` extracts the full diagnostic output set.
An explicit tuple selects additional outputs.

`years` can extend the prediction period, provided all observation
years remain included and the simulation interval is respected.
"""
function predict(
    problem::CalibrationProblem,
    theta::NamedTuple;
    variables=:likelihood,
    years=nothing,
)
    required = Symbol[:notifications]
    observation_years = [obs.year for obs in problem.observations]

    if !isnothing(problem.recurrence)
        push!(required, :recurrent_notifications)
        append!(
            observation_years,
            (r.year for r in problem.recurrence.rows),
        )
    end

    if !isnothing(problem.site)
        append!(
            required,
            (:pulmonary_notifications, :extrapulmonary_notifications),
        )
        append!(
            observation_years,
            (r.year for r in problem.site.rows),
        )
    end

    sort!(observation_years)
    unique!(observation_years)

    requested = if variables === :likelihood
        Tuple(required)
    elseif isnothing(variables)
        calibration_diagnostic_variables(problem.model)
    elseif variables isa Tuple && all(v -> v isa Symbol, variables)
        variables
    else
        throw(ArgumentError(
            "variables must be :likelihood, nothing, or a tuple of Symbols"
        ))
    end

    selected = Tuple(unique(vcat(collect(requested), required)))

    prediction_years = isnothing(years) ?
                       observation_years : Int.(collect(years))

    isempty(prediction_years) &&
        throw(ArgumentError("No prediction years"))

    length(unique(prediction_years)) == length(prediction_years) ||
        throw(ArgumentError("Duplicate prediction years"))

    all(y -> problem.start_year <= y < problem.end_year, prediction_years) ||
        throw(ArgumentError("Prediction year outside simulation interval"))

    all(y -> y in prediction_years, observation_years) ||
        throw(ArgumentError(
            "Prediction years must include all observation years"
        ))

    sort!(prediction_years)

    sol = simulate_from_draw(
        problem.simulation,
        model_draw(problem, theta),
    )

    successful_retcode(sol) ||
        throw(ErrorException("ODE simulation failed: $(sol.retcode)"))

    return model_outputs(
        problem.model,
        sol;
        variables=selected,
        years=prediction_years,
        age_breaks=problem.age_breaks,
    )
end


# Preserve the existing public convenience method.
notification_fit_rows(
    problem::CalibrationProblem,
    output,
) = notification_fit_rows(
    problem.observations,
    problem.age_breaks,
    output,
)


"""
    calibration_loglikelihood(
        problem,
        theta;
        output=nothing,
    )

Evaluate the combined observation likelihood.

Supply previously computed model outputs to avoid
repeating the ODE simulation.
"""
function calibration_likelihood_components(
    problem::CalibrationProblem,
    theta::NamedTuple;
    output=nothing,
)
    out = isnothing(output) ?
          predict(problem, theta) :
          output

    ll_notifications = notification_loglikelihood(
        problem.observation_model,
        problem.observations,
        out,
        problem.age_breaks,
        theta,
    )

    ll_deaths = treatment_death_loglikelihood(
        problem.treatment_deaths,
        theta,
    )
    ll_recurrence = recurrence_loglikelihood(
        problem.recurrence,
        out,
    )
    ll_site = site_loglikelihood(problem.site, out)

    return (
        notifications=ll_notifications,
        recurrence=ll_recurrence,
        site=ll_site,
        treatment_deaths=ll_deaths,
    )
end

function calibration_loglikelihood(
    problem::CalibrationProblem,
    theta::NamedTuple;
    output=nothing,
)
    components = calibration_likelihood_components(
        problem, theta; output)

    all(isfinite, values(components)) || return -Inf

    return sum(values(components))
end


"""
    calibration_logprior(problem, theta)

Prior density in original parameter coordinates.
"""
function calibration_logprior(
    problem::CalibrationProblem,
    theta::NamedTuple,
)
    all(
        name -> haskey(theta, name),
        keys(problem.prior),
    ) || throw(ArgumentError(
        "Missing calibration parameters"
    ))

    return sum(
        logpdf(dist, getproperty(theta, name))
        for (name, dist) in pairs(problem.prior)
    )
end


"""
    calibration_logposterior(problem, theta)

Unnormalised log posterior.
"""
function calibration_logposterior(
    problem::CalibrationProblem,
    theta::NamedTuple,
)
    lp = calibration_logprior(problem, theta)

    isfinite(lp) || return -Inf

    return lp + calibration_loglikelihood(
        problem,
        theta,
    )
end


using Random
using Distributions: median, quantile
using Optim
using ADTypes: AutoForwardDiff, AutoFiniteDiff
using LineSearches

abstract type AbstractCalibrationFit end

struct MAPFit{P,T,R} <: AbstractCalibrationFit
    problem::P
    parameters::T
    log_prior::Float64
    log_likelihood::Float64
    log_posterior::Float64
    converged::Bool
    optim_result::R
    runs::Vector{Any}
end

struct MLEFit{P,T,F,R} <: AbstractCalibrationFit
    problem::P
    parameters::T
    fixed::F
    log_likelihood::Float64
    converged::Bool
    optim_result::R
    runs::Vector{Any}
    n_parameters::Int
end

# ------------------------------------------------------------
# Parameter transformations
# ------------------------------------------------------------

# Transform a parameter from its natural support to R.
function _to_unconstrained(x, dist)
    lo = minimum(dist)
    hi = maximum(dist)

    if isfinite(lo) && isfinite(hi)
        lo < x < hi ||
            throw(ArgumentError(
                "Initial value outside open parameter support"
            ))
        return log((x - lo) / (hi - x))

    elseif isfinite(lo)
        x > lo || throw(ArgumentError(
            "Initial value must exceed $lo"
        ))
        return log(x - lo)

    elseif isfinite(hi)
        x < hi || throw(ArgumentError(
            "Initial value must be below $hi"
        ))
        return log(hi - x)

    else
        return Float64(x)
    end
end

function _from_unconstrained(z, dist)
    lo = minimum(dist)
    hi = maximum(dist)

    if isfinite(lo) && isfinite(hi)
        # Stable logistic transformation.
        s = z >= 0 ?
            inv(1 + exp(-z)) :
            exp(z) / (1 + exp(z))

        return lo + (hi - lo) * s

    elseif isfinite(lo)
        return lo + exp(z)

    elseif isfinite(hi)
        return hi - exp(z)

    else
        return z
    end
end

# ------------------------------------------------------------
# Parameter assembly
# ------------------------------------------------------------

function _complete_parameters(
    prior::NamedTuple,
    fixed::NamedTuple,
    free::NamedTuple,
)
    # Preserve the ordering of the original calibration prior.
    names = keys(prior)

    return NamedTuple{names}(
        Tuple(
            haskey(fixed, name) ?
            getproperty(fixed, name) :
            getproperty(free, name)
            for name in names
        )
    )
end

function _free_priors(
    prior::NamedTuple,
    fixed::NamedTuple,
)
    all(k -> haskey(prior, k), keys(fixed)) ||
        throw(ArgumentError("Unknown fixed parameter"))

    names = Tuple(
        k for k in keys(prior) if !haskey(fixed, k)
    )

    isempty(names) &&
        throw(ArgumentError(
            "At least one parameter must remain free"
        ))

    return NamedTuple{names}(
        Tuple(getproperty(prior, k) for k in names)
    )
end

# ------------------------------------------------------------
# Unified optimisation
# ------------------------------------------------------------

function _optimise(objective, z0, optimizer, options)
    if optimizer == :nelder_mead
        return Optim.optimize(
            objective, z0, Optim.NelderMead(), options
        )
    end

    backend = if optimizer == :lbfgs
        AutoForwardDiff()
    elseif optimizer == :lbfgs_fd
        AutoFiniteDiff()
    else
        throw(ArgumentError("Unknown optimiser: $optimizer"))
    end

    return Optim.optimize(
        objective,
        z0,
        Optim.LBFGS(
            linesearch=LineSearches.BackTracking(),
        ),
        options;
        autodiff=backend,
    )
end

function _invalid_calibration_trial(err)
    if err isa ErrorException
        return startswith(err.msg, "ODE simulation failed:")
    end

    if err isa ArgumentError
        message = sprint(showerror, err)

        return any(
            text -> occursin(text, message),
            (
                "K must lie in (0, 1)",
                "Initialisation produces a negative latent population",
                "Negative epidemiological population",
            ),
        )
    end

    return false
end

function _fit_calibration(
    problem::CalibrationProblem;
    method::Symbol,
    optimizer::Symbol=:nelder_mead,
    fixed::NamedTuple=NamedTuple(),
    initial=nothing,
    rng::AbstractRNG=Random.default_rng(),
    nstarts::Int=3,
    iterations::Int=3000,
    show_trace::Bool=false,
)
    method in (:map, :mle) ||
        throw(ArgumentError("Unknown fitting method"))

    optimizer in (
        :nelder_mead,
        :lbfgs,
        :lbfgs_fd,
    ) || throw(ArgumentError("Unknown optimiser"))

    nstarts >= 1 ||
        throw(ArgumentError("nstarts must be positive"))

    iterations >= 1 ||
        throw(ArgumentError("iterations must be positive"))

    all(k -> haskey(problem.prior, k), keys(fixed)) ||
        throw(ArgumentError("Unknown fixed parameter"))

    free_priors = _free_priors(problem.prior, fixed)
    names = keys(free_priors)
    distributions = values(free_priors)

    function unpack(z)
        free = NamedTuple{names}(
            ntuple(
                j -> _from_unconstrained(
                    z[j], distributions[j]
                ),
                length(names),
            )
        )

        return _complete_parameters(
            problem.prior, fixed, free
        )
    end

    function pack(theta)
        return [
            _to_unconstrained(
                getproperty(theta, name),
                getproperty(free_priors, name),
            )
            for name in names
        ]
    end


    function objective(z)
        # Reject nonfinite transformed parameters.
        all(isfinite, z) || return 1e100

        theta = unpack(z)

        # Reject nonfinite natural parameters.
        all(isfinite, Base.values(theta)) || return 1e100

        value = try
            if method == :map
                calibration_logposterior(problem, theta)
            else
                calibration_loglikelihood(problem, theta)
            end

        catch err
            _invalid_calibration_trial(err) || rethrow()
            return 1e100
        end

        return isfinite(value) ? -value : 1e100
    end

    # Prior-based starts are a numerical convenience only.
    # The MLE objective never evaluates the prior density.
    starting_points = Any[]

    if !isnothing(initial)
        push!(starting_points, pack(initial))
    else
        centre = map(median, free_priors)
        push!(starting_points, pack(centre))
    end

    for _ in 2:nstarts
        draw = map(d -> rand(rng, d), free_priors)
        push!(starting_points, pack(draw))
    end

    runs = Any[]
    best = nothing

    options = Optim.Options(
        iterations=iterations,
        show_trace=show_trace,
    )

    for z0 in starting_points
        result = _optimise(objective, z0, optimizer, options)

        push!(runs, result)

        value = Optim.minimum(result)

        if isfinite(value) &&
            value < 1e100 &&
            (isnothing(best) || value < Optim.minimum(best))
            best = result
        end
    end

    theta = unpack(Optim.minimizer(best))
    ll = calibration_loglikelihood(problem, theta)

    isfinite(ll) ||
        error("Optimiser returned invalid likelihood")

    if method == :map
        lp = calibration_logprior(problem, theta)

        return MAPFit(
            problem,
            theta,
            lp,
            ll,
            lp + ll,
            Optim.converged(best),
            best,
            runs,
        )
    else
        return MLEFit(
            problem,
            theta,
            fixed,
            ll,
            Optim.converged(best),
            best,
            runs,
            length(names),
        )
    end
end

# ------------------------------------------------------------
# Public API
# ------------------------------------------------------------

"""
    fit_map(problem; fixed=NamedTuple(), kwargs...)

Maximise the log posterior in original parameter
coordinates, optionally fixing selected parameters.
"""
function fit_map(
    problem::CalibrationProblem;
    kwargs...,
)
    return _fit_calibration(
        problem;
        method=:map,
        kwargs...,
    )
end

"""
    fit_mle(problem; fixed=NamedTuple(), kwargs...)

Maximise the likelihood. Priors determine parameter
supports and starting points, but do not contribute
to the objective.
"""
function fit_mle(
    problem::CalibrationProblem;
    kwargs...,
)
    return _fit_calibration(
        problem;
        method=:mle,
        kwargs...,
    )
end

# Shared prediction dispatch.
predict(fit::AbstractCalibrationFit) =
    predict(fit.problem, fit.parameters)


using Statistics: mean, std

"""
    calibration_diagnostics(fit)

Return fitted predictions, detailed observation records,
annual totals across reported age groups, and Pearson
residuals.

Annual totals include only the reported age groups.
Pearson residuals use the marginal observation variance.
"""
function calibration_diagnostics(
    fit::AbstractCalibrationFit,
)

    output = predict(fit)

    rows = notification_fit_rows(
        fit.problem,
        output,
    )

    detailed = map(rows) do row

        variance = observation_variance(
            fit.problem.observation_model,
            row.expected,
            fit.parameters,
        )

        residual = row.observed - row.expected

        pearson = variance > 0 ?
                  residual / sqrt(variance) :
                  NaN

        return (
            row...,
            residual=residual,
            pearson_residual=pearson,
        )
    end

    years = [
        obs.year
        for obs in fit.problem.observations
    ]

    national = map(years) do year

        group = filter(
            row -> row.year == year,
            rows,
        )

        return (
            year=year,
            observed=sum(
                row.observed for row in group
            ),
            expected=sum(
                row.expected for row in group
            ),
        )
    end

    return (
        predictions=output,
        age=detailed,
        national=national,
        n_observations=length(rows),
        mean_pearson=mean(
            row.pearson_residual for row in detailed
        ),
        sd_pearson=std(
            row.pearson_residual for row in detailed
        ),
    )
end


using CSV
using DataFrames
using CairoMakie: save

function save_calibration(
    fit::AbstractCalibrationFit,
    directory::AbstractString;
    diagnostics=calibration_diagnostics(fit),
    figures=(
        national=plot_calibration_national(
            fit; diagnostics=diagnostics
        ),
        age=plot_calibration_by_age(
            fit; diagnostics=diagnostics
        ),
    ),
)
    mkpath(directory)

    prefix = fit isa MAPFit ? "map" : "mle"

    parameter_table = DataFrame(
        parameter=string.(collect(keys(fit.parameters))),
        estimate=Float64.(collect(Base.values(fit.parameters))),
    )

    CSV.write(
        joinpath(directory, "$(prefix)_parameters.csv"),
        parameter_table,
    )

    CSV.write(
        joinpath(directory, "$(prefix)_notification_fit.csv"),
        DataFrame(diagnostics.age),
    )

    CSV.write(
        joinpath(directory, "$(prefix)_national_fit.csv"),
        DataFrame(diagnostics.national),
    )

    metrics = [
        "log_likelihood",
        "converged",
        "n_observations",
        "mean_pearson",
        "sd_pearson",
    ]

    values = Any[
        fit.log_likelihood,
        fit.converged,
        diagnostics.n_observations,
        diagnostics.mean_pearson,
        diagnostics.sd_pearson,
    ]

    if fit isa MAPFit
        append!(metrics, [
            "log_prior",
            "log_posterior",
        ])
        append!(values, [
            fit.log_prior,
            fit.log_posterior,
        ])
    else
        push!(metrics, "n_parameters")
        push!(values, fit.n_parameters)
    end

    CSV.write(
        joinpath(directory, "$(prefix)_summary.csv"),
        DataFrame(
            metric=metrics,
            value=string.(values),
        ),
    )

    for (name, fig) in pairs(figures)
        save(
            joinpath(
                directory,
                "$(prefix)_$(name).png",
            ),
            fig,
        )
    end

    return directory
end
