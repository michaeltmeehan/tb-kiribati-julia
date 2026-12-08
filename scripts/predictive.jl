# Run conditional prior or posterior predictive epidemiology.

# `kind=:prior` samples the six calibrated parameters from their priors and
# adds annual lognormal effect and NB2 observation variation. `:posterior`
# propagates saved MCMC parameters through deterministic epidemiology; its
# notification outputs are latent expected values, not simulated counts.
include(joinpath(@__DIR__, "common", "kiribati_calibration.jl"))
include(joinpath(@__DIR__, "DoddExtended", "prior_predictive.jl"))
include(joinpath(@__DIR__, "DoddExtended", "posterior_epidemiology_doddextended.jl"))

function predictive(kind::Symbol; kwargs...)
    kind == :prior && return run_prior_predictive(; kwargs...)
    kind == :posterior && return run_posterior_predictive(; kwargs...)
    throw(ArgumentError("kind must be :prior or :posterior"))
end

# Example from the Julia REPL:
#   include("scripts/predictive.jl")
#   prior = predictive(:prior; draws=500, seed=20261125)
#   posterior = predictive(:posterior; draws=500, seed=20261125)
