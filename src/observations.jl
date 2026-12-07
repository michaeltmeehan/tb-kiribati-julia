
using Distributions: NegativeBinomial, logpdf
using LinearAlgebra: SymTridiagonal, eigen

"""
Independent NB2 observations:

    Var(Y) = mu + sigma_obs^2 * mu^2
"""
struct NB2Observation{D}
    sigma_prior::D
end


"""
    AnnualRandomEffectNB2Observation(
        sigma_prior,
        tau_prior;
        quadrature_order=30,
    )

NB2 observation model with a shared annual lognormal effect.

    Z_t ~ Normal(0, 1)

    m_t = exp(tau_year * Z_t - tau_year^2 / 2)

    Y[t,g] | Z_t ~ NB2(mu[t,g] * m_t, sigma_obs)

The random effect is integrated out by Gaussian quadrature.
The multiplier is centred so its expectation is one.
"""
struct AnnualRandomEffectNB2Observation{D,E}
    sigma_prior::D
    tau_prior::E
    nodes::Vector{Float64}
    weights::Vector{Float64}
end


"""
    calibration_normal_quadrature(n)

Nodes and weights for integration against N(0,1).
Weights sum to one.
"""
function calibration_normal_quadrature(n::Integer)
    n >= 1 || throw(ArgumentError(
        "quadrature_order must be positive"
    ))

    offdiagonal = sqrt.(Float64.(1:(n-1)))

    eig = eigen(
        SymTridiagonal(
            zeros(Float64, n),
            offdiagonal,
        )
    )

    nodes = collect(eig.values)
    weights = collect(abs2.(eig.vectors[1, :]))

    return nodes, weights
end


function AnnualRandomEffectNB2Observation(
    sigma_prior,
    tau_prior;
    quadrature_order::Int=30,
)
    nodes, weights =
        calibration_normal_quadrature(quadrature_order)

    return AnnualRandomEffectNB2Observation(
        sigma_prior,
        tau_prior,
        nodes,
        weights,
    )
end


"""
    nb2_loglikelihood(y, mu, sigma)

NB2 log probability for a count y, with

    Var(Y) = mu + sigma^2 * mu^2
"""
function nb2_loglikelihood(
    y::Integer,
    mu::Real,
    sigma::Real,
)
    if y < 0 ||
        !isfinite(mu) || mu < 0 ||
        !isfinite(sigma) || sigma <= 0
        return -Inf
    end

    if mu == 0
        return y == 0 ? 0.0 : -Inf
    end

    phi = inv(sigma^2)

    if !isfinite(phi) || phi <= 0
        return -Inf
    end

    p = phi / (phi + mu)

    return logpdf(
        NegativeBinomial(phi, p),
        y,
    )
end


# ------------------------------------------------------------
# Observation-model priors
# ------------------------------------------------------------

observation_priors(obs::NB2Observation) = (
    sigma_obs=obs.sigma_prior,
)

observation_priors(
    obs::AnnualRandomEffectNB2Observation
) = (
    sigma_obs=obs.sigma_prior,
    tau_year=obs.tau_prior,
)


# ------------------------------------------------------------
# Marginal observation variances
# ------------------------------------------------------------

function observation_variance(
    ::NB2Observation,
    mu::Real,
    theta,
)
    return mu + theta.sigma_obs^2 * mu^2
end


function observation_variance(
    ::AnnualRandomEffectNB2Observation,
    mu::Real,
    theta,
)
    sigma = theta.sigma_obs
    tau = theta.tau_year

    return mu + mu^2 * (
        (1 + sigma^2) * exp(tau^2) - 1
    )
end


# ------------------------------------------------------------
# Independent NB2 likelihood for one year
# ------------------------------------------------------------

"""
    observation_year_loglikelihood(obs, rows, theta)

Joint log-likelihood for all reported age categories
within one year.
"""
function observation_year_loglikelihood(
    ::NB2Observation,
    rows,
    theta,
)
    ll = 0.0

    for row in rows
        term = nb2_loglikelihood(
            row.observed,
            row.expected,
            theta.sigma_obs,
        )

        isfinite(term) || return -Inf

        ll += term
    end

    return ll
end


# ------------------------------------------------------------
# Shared annual random-effect likelihood
# ------------------------------------------------------------


function observation_year_loglikelihood(
    obs::AnnualRandomEffectNB2Observation,
    rows,
    theta,
)
    sigma = theta.sigma_obs
    tau = theta.tau_year

    if !isfinite(sigma) || sigma <= 0 ||
        !isfinite(tau) || tau < 0
        return -Inf
    end

    # Exact independent-NB2 limit.
    if iszero(tau)
        return observation_year_loglikelihood(
            NB2Observation(obs.sigma_prior),
            rows,
            theta,
        )
    end

    # map preserves parameter-dependent numerical types,
    # including ForwardDiff.Dual.
    logs = map(eachindex(obs.nodes)) do k
        multiplier = exp(
            tau * obs.nodes[k] - tau^2 / 2
        )

        ll = log(obs.weights[k])

        for row in rows
            term = nb2_loglikelihood(
                row.observed,
                row.expected * multiplier,
                sigma,
            )

            # An impossible node contributes zero
            # likelihood, represented by log(0) = -Inf.
            if !isfinite(term)
                return -Inf
            end

            ll += term
        end

        return ll
    end

    # Stable log-sum-exp over the quadrature nodes.
    m = maximum(logs)

    # Every quadrature node has zero likelihood.
    isfinite(m) || return -Inf

    return m + log(
        sum(exp(x - m) for x in logs)
    )
end


"""
    notification_fit_rows(observations, age_breaks, output)

Aggregate predicted notifications into the observed
age categories, including combined categories.

Returns one record per observed count.
"""
function notification_fit_rows(
    observations,
    age_breaks,
    output,
)
    hasproperty(output, :notifications) ||
        throw(ArgumentError(
            "Missing notification output"
        ))

    predicted = output.notifications

    size(predicted, 1) == length(age_breaks) - 1 ||
        throw(DimensionMismatch(
            "Age dimension mismatch"
        ))

    rows = NamedTuple[]

    for obs in observations
        j = findfirst(==(obs.year), output.years)

        isnothing(j) &&
            throw(ArgumentError(
                "Missing prediction year $(obs.year)"
            ))

        for (label, y, groups) in zip(
            obs.labels,
            obs.counts,
            obs.groups,
        )
            mu = sum(
                predicted[g, j]
                for g in groups
            )

            push!(rows, (
                year=obs.year,
                age_group=label,
                observed=y,
                expected=mu,
            ))
        end
    end

    return rows
end


"""
    notification_loglikelihood(
        observation_model,
        observations,
        output,
        age_breaks,
        theta,
    )

Evaluate the notification observation likelihood.

For annual random-effect models, observations from
the same year are evaluated jointly, with the
shared random effect integrated out.
"""
function notification_loglikelihood(
    observation_model,
    observations,
    output,
    age_breaks,
    theta,
)
    rows = notification_fit_rows(
        observations,
        age_breaks,
        output,
    )

    ll_notifications = 0.0
    offset = 1

    for observation in observations
        n = length(observation.counts)

        yearly_rows = @view rows[
            offset:(offset+n-1)
        ]

        term = observation_year_loglikelihood(
            observation_model,
            yearly_rows,
            theta,
        )

        isfinite(term) || return -Inf

        ll_notifications += term
        offset += n
    end

    return ll_notifications
end


using Distributions: Binomial, logpdf
import Distributions

"""
Conditional binomial observation model for deaths among
registered treatment cohorts.

By default, exclude 2024 because WHO changed the
treatment-outcome reporting definition.
"""
struct TreatmentDeathObservation{R}
    rows::R
    treatment_duration::Float64
    background_hazard::Float64
end

function TreatmentDeathObservation(
    rows;
    include_2024::Bool=false,
    treatment_duration::Real=0.5,
    background_hazard::Real=0.0,
)
    isfinite(treatment_duration) && treatment_duration > 0 ||
        throw(ArgumentError("Invalid treatment duration"))

    isfinite(background_hazard) && background_hazard >= 0 ||
        throw(ArgumentError("Invalid background mortality"))

    selected = [
        r for r in rows
              if include_2024 || r.year != 2024
    ]

    isempty(selected) &&
        throw(ArgumentError("No treatment cohorts selected"))

    length(unique(r.year for r in selected)) ==
        length(selected) ||
        throw(ArgumentError("Duplicate treatment cohort year"))

    for r in selected
        ismissing(r.died) &&
            throw(ArgumentError(
                "Missing deaths in $(r.year)"
            ))

        ismissing(r.cohort_size) &&
            throw(ArgumentError(
                "Missing cohort size in $(r.year)"
            ))

        r.cohort_size > 0 ||
            throw(ArgumentError(
                "Nonpositive cohort size in $(r.year)"
            ))

        0 <= r.died <= r.cohort_size ||
            throw(ArgumentError(
                "Invalid deaths in $(r.year)"
            ))
    end

    return TreatmentDeathObservation(
        selected,
        Float64(treatment_duration),
        Float64(background_hazard),
    )
end


function treatment_death_probability(
    obs::TreatmentDeathObservation,
    theta::NamedTuple,
)
    haskey(theta, :treatment_cfr) ||
        throw(ArgumentError(
            "Missing treatment_cfr parameter"
        ))

    q = theta.treatment_cfr
    0 <= q <= 1 || return NaN

    tau = inv(obs.treatment_duration)
    mu = obs.background_hazard

    return (q * tau + mu) / (tau + mu)
end


treatment_death_loglikelihood(::Nothing, theta) = 0.0

function treatment_death_loglikelihood(
    obs::TreatmentDeathObservation,
    theta::NamedTuple,
)
    p = treatment_death_probability(obs, theta)

    isfinite(p) && 0 <= p <= 1 || return -Inf

    return sum(
        logpdf(
            Binomial(r.cohort_size, p),
            r.died,
        )
        for r in obs.rows
    )
end


function treatment_death_fit_rows(
    obs::TreatmentDeathObservation,
    theta::NamedTuple,
)
    p = treatment_death_probability(obs, theta)

    return [
        (
            year=r.year,
            cohort_size=r.cohort_size,
            observed_deaths=r.died,
            expected_deaths=r.cohort_size * p,
            observed_fraction=r.died / r.cohort_size,
            expected_fraction=p,
        )
        for r in obs.rows
    ]
end

function treatment_cfr_posterior(
    obs::TreatmentDeathObservation,
    prior::Distributions.Beta,
)
    iszero(obs.background_hazard) ||
        throw(ArgumentError(
            "Conjugate calibration requires zero background hazard"
        ))

    α, β = Distributions.params(prior)

    D = sum(r.died for r in obs.rows)
    N = sum(r.cohort_size for r in obs.rows)

    return Distributions.Beta(
        α + D,
        β + N - D,
    )
end

using Distributions: Binomial, logpdf

"""
National recurrent notifications conditional on the
observed total notifications in each year.

The two input datasets are the cleaned WHO national
and recurrent notification CSVs.
"""
struct RecurrentTBObservation{R}
    rows::R
end

function RecurrentTBObservation(
    recurrent_notifications,
    national_notifications,
)
    totals = Dict(
        r.year => r.cases for r in national_notifications
    )

    rows = NamedTuple[]

    for r in recurrent_notifications
        year = r.year

        haskey(totals, year) ||
            throw(ArgumentError(
                "Missing national notifications for $year"
            ))

        total = totals[year]
        recurrent = r.cases

        (
            total isa Integer &&
                recurrent isa Integer &&
                0 <= recurrent <= total
        ) || throw(ArgumentError(
            "Invalid recurrent or national count in $year"
        ))

        push!(rows, (
            year=year,
            total=total,
            recurrent=recurrent,
        ))
    end

    length(unique(r.year for r in rows)) ==
        length(rows) ||
        throw(ArgumentError("Duplicate recurrence year"))

    sort!(rows; by=r -> r.year)

    return RecurrentTBObservation(rows)
end


recurrence_loglikelihood(::Nothing, output) = 0.0

"""
Evaluate the conditional recurrence likelihood.

Requires output.recurrent_notifications, a matrix
with exactly the same age/year dimensions as
output.notifications.

These recurrent predictions are NOT currently
produced by the unaugmented Dodd model.
"""
function recurrence_loglikelihood(
    obs::RecurrentTBObservation,
    output,
)
    hasproperty(output, :recurrent_notifications) ||
        throw(ArgumentError(
            "Model must provide recurrent_notifications"
        ))

    total_pred = output.notifications
    recurrent_pred = output.recurrent_notifications

    size(total_pred) == size(recurrent_pred) ||
        throw(DimensionMismatch(
            "Total and recurrent prediction shapes differ"
        ))

    ll = 0.0

    for r in obs.rows
        j = findfirst(==(r.year), output.years)

        isnothing(j) &&
            throw(ArgumentError(
                "Missing prediction year $(r.year)"
            ))

        total = sum(@view total_pred[:, j])
        recurrent = sum(@view recurrent_pred[:, j])

        if !(isfinite(total) && total > 0 &&
            isfinite(recurrent) &&
            0 <= recurrent <= total)
            return -Inf
        end

        p = recurrent / total

        ll += logpdf(
            Binomial(r.total, p),
            r.recurrent,
        )
    end

    return ll
end

using Distributions: Binomial, logpdf

"""
    SiteTBObservation(rows)

Annual pulmonary and extrapulmonary notifications, conditional on their
reported site-classified total. `rows` may be returned by
`load_site_notifications`; incomplete or unclassified totals are not imputed.
"""
struct SiteTBObservation{R}
    rows::R
end

function SiteTBObservation(rows::AbstractVector)
    clean = NamedTuple[]
    for r in rows
        year = Int(r.year)
        pulmonary = Int(r.pulmonary)
        extrapulmonary = Int(r.extrapulmonary)
        total = Int(r.total)

        (pulmonary >= 0 && extrapulmonary >= 0 &&
            pulmonary + extrapulmonary == total) ||
            throw(ArgumentError("Invalid site counts in $year"))

        push!(clean, (; year, pulmonary, extrapulmonary, total))
    end

    length(unique(r.year for r in clean)) == length(clean) ||
        throw(ArgumentError("Duplicate site observation year"))

    sort!(clean; by=r -> r.year)
    return SiteTBObservation{typeof(clean)}(clean)
end

site_loglikelihood(::Nothing, output) = 0.0

"""
Conditional binomial likelihood for the pulmonary fraction among
site-classified notifications. The site total is NOT another count likelihood.
"""
function site_loglikelihood(obs::SiteTBObservation, output)
    hasproperty(output, :pulmonary_notifications) &&
        hasproperty(output, :extrapulmonary_notifications) ||
        throw(ArgumentError(
            "Model must provide both site notification outputs"
        ))

    pulmonary = output.pulmonary_notifications
    extrapulmonary = output.extrapulmonary_notifications

    size(pulmonary) == size(extrapulmonary) ||
        throw(DimensionMismatch("Site output dimensions differ"))

    ll = 0.0

    for r in obs.rows
        j = findfirst(==(r.year), output.years)
        isnothing(j) &&
            throw(ArgumentError("Missing site prediction year $(r.year)"))

        predicted_pulmonary = sum(@view pulmonary[:, j])
        predicted_extrapulmonary = sum(@view extrapulmonary[:, j])
        total = predicted_pulmonary + predicted_extrapulmonary

        if !(isfinite(predicted_pulmonary) &&
            isfinite(predicted_extrapulmonary) &&
            predicted_pulmonary >= 0 &&
            predicted_extrapulmonary >= 0 &&
            total > 0)
            return -Inf
        end

        ll += logpdf(
            Binomial(
                r.total,
                predicted_pulmonary / total,
            ),
            r.pulmonary,
        )
    end

    return ll
end