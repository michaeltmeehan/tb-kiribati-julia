# Run deterministic, MAP/MLE, or posterior-paired TB projections.
include(joinpath(@__DIR__, "common", "kiribati_calibration.jl"))
include(joinpath(@__DIR__, "projections", "deterministic.jl"))
include(joinpath(@__DIR__, "projections", "calibrated.jl"))

function projections(kind::Symbol=:deterministic; kwargs...)
    kind == :deterministic && return run_deterministic_projections(; kwargs...)
    kind in (:map, :mle) && return run_calibrated_projections(; merge((fit=kind,), (; kwargs...))...)
    kind == :posterior && return run_calibrated_projections(; merge((ndraws=100,), (; kwargs...))...)
    throw(ArgumentError("kind must be :deterministic, :map, :mle or :posterior"))
end

# Examples:
#   include("scripts/projections.jl")
#   deterministic = projections(:deterministic)
#   map_projection = projections(:map)
#   posterior_projection = projections(:posterior; ndraws=20, seed=20261125)
