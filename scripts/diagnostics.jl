# Run calibration fit and data diagnostics for the saved MAP result.
using TBKiribatiJulia
using CSV, DataFrames, MCMCChains

include(joinpath(@__DIR__, "common", "kiribati_calibration.jl"))
include(joinpath(@__DIR__, "DoddExtended", "diagnose_calibration.jl"))

function diagnostics(; nsim=3000, seed=2026, output_dir=nothing,
        map_dir=joinpath(@__DIR__, "..", "results", "DoddExtended", "six_parameter_map"))
    config = kiribati_calibration_configuration()
    theta = load_kiribati_calibration_parameters(config, map_dir)
    metadata = CSV.read(joinpath(map_dir, "run_metadata.csv"), DataFrame)
    convergence = Dict(String(r.key) =>
        (ismissing(r.value) ? "" : string(r.value)) for r in eachrow(metadata))
    haskey(convergence, "converged") ||
        error("Calibration run metadata lacks convergence status")
    ll = TBKiribatiJulia.calibration_loglikelihood(config.problem, theta)
    lp = TBKiribatiJulia.calibration_logprior(config.problem, theta)
    fit = (problem=config.problem, parameters=theta,
        converged=convergence["converged"] == "true",
        log_likelihood=ll, log_posterior=lp + ll)

    outdir = isnothing(output_dir) ? joinpath(@__DIR__, "..", "results",
        "DoddExtended", "current_calibration") : output_dir
    mkpath(outdir)
    result = diagnose_dodd_calibration(fit; nsim, seed, output_dir=outdir)

    posterior_path = joinpath(@__DIR__, "..", "results", "DoddExtended",
        "six_parameter_turing", "posterior_draws.csv")
    if isfile(posterior_path)
        draws = validate_kiribati_mcmc_provenance(config, posterior_path)
        chain_ids = sort(unique(draws.chain))
        iterations = sort(unique(draws.iteration))
        free = config.free
        values = Array{Float64}(undef, length(iterations), length(free), length(chain_ids))
        for (j, chain_id) in enumerate(chain_ids)
            chain = sort(filter(r -> r.chain == chain_id, draws), :iteration)
            nrow(chain) == length(iterations) || error("MCMC chains have unequal lengths")
            values[:, :, j] = Matrix(chain[:, collect(free)])
        end
        chain_data = MCMCChains.Chains(values, collect(free))
        open(joinpath(outdir, "mcmc_convergence.txt"), "w") do io
            show(io, MIME("text/plain"), MCMCChains.describe(chain_data))
            println(io)
        end
        prior_posterior = NamedTuple[]
        for name in free
            prior_q = quantile(getproperty(config.problem.prior, name), [0.025, 0.5, 0.975])
            posterior_q = quantile(draws[!, name], [0.025, 0.5, 0.975])
            push!(prior_posterior, (parameter=String(name),
                prior_q025=prior_q[1], prior_median=prior_q[2], prior_q975=prior_q[3],
                posterior_q025=posterior_q[1], posterior_median=posterior_q[2],
                posterior_q975=posterior_q[3]))
        end
        CSV.write(joinpath(outdir, "prior_posterior_parameters.csv"),
            DataFrame(prior_posterior))
    end
    return result
end

# Example:
#   include("scripts/diagnostics.jl")
#   report = diagnostics(nsim=1000, seed=20261125)
