# Authoritative DoddExtended MAP, MLE and MCMC workflow.
include(joinpath(@__DIR__, "DoddExtended", "calibrate.jl"))

# Example:
#   include("scripts/calibrate.jl")
#   map_fit = calibrate(:map)
#   mle_fit = calibrate(:mle)
#   chains = calibrate(:mcmc; chains=4, warmup=1500, samples=2500)
