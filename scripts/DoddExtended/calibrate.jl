# Unified DoddExtended MAP, MLE and Turing/AdvancedMH calibration.
# From the Julia REPL:
#   include("scripts/DoddExtended/calibrate.jl")
#   map_fit = calibrate(:map)
#   mle_fit = calibrate(:mle; iterations=1000)
#   chains = calibrate(:mcmc; chains=4, warmup=1500, samples=2500)

using TBKiribatiJulia
using CSV, DataFrames, Random, Statistics
using Distributions: Normal, truncated, median, params, quantile, NegativeBinomial, logpdf
using Optim
using Turing, AdvancedMH, MCMCChains, ForwardDiff, LinearAlgebra

include(joinpath(@__DIR__, "..", "common", "kiribati_calibration.jl"))

const TB = TBKiribatiJulia

primal(x::ForwardDiff.Dual) = ForwardDiff.value(x)
primal(x::Real) = x

function _invalid_mcmc_proposal(err)
    err isa ErrorException &&
        startswith(err.msg, "ODE simulation failed:") && return true
    if err isa ArgumentError
        message = sprint(showerror, err)
        return any(text -> occursin(text, message), (
            "K must lie in (0, 1)",
            "Initialisation produces a negative latent population",
            "Negative epidemiological population",
        ))
    end
    return false
end

function _mcmc_loglikelihood(problem, theta)
    try
        return TBKiribatiJulia.calibration_loglikelihood(problem, theta)
    catch err
        _invalid_mcmc_proposal(err) || rethrow()
        return -Inf
    end
end

# These are the six constrained prior sites used by the retained Turing
# parameterisation. Their order and distributions come from the shared config.
@model function kiribati_six_parameter_posterior(problem, defaults, prior)
    beta ~ prior.beta
    Lambda0 ~ prior.Lambda0
    nu ~ prior.nu
    omega ~ prior.omega
    detection_logitK ~ prior.detection_logitK
    r_SP ~ prior.r_SP

    theta = merge(defaults, (
        beta=Float64(primal(beta)),
        Lambda0=Float64(primal(Lambda0)),
        nu=Float64(primal(nu)),
        omega=Float64(primal(omega)),
        detection_logitK=Float64(primal(detection_logitK)),
        r_SP=Float64(primal(r_SP)),
    ))
    loglikelihood = _mcmc_loglikelihood(problem, theta)
    Turing.@addlogprob! loglikelihood
end

function _calibration_outputs!(fit, config, initial, directory)
    mkpath(directory)
    components_initial = TB.calibration_likelihood_components(
        fit.problem, initial)
    out = TB.predict(fit.problem, fit.parameters; variables=(
        :population, :incidence, :notifications, :mortality,
        :untreated_mortality, :treatment_mortality,
        :recurrent_notifications, :pulmonary_notifications,
        :extrapulmonary_notifications,
        :latent_prevalence, :untreated_active_prevalence,
        :primary_infections, :reinfections,
        :fast_progression, :slow_progression, :relapse,
    ))
    components_fitted = TB.calibration_likelihood_components(
        fit.problem, fit.parameters; output=out)
    total = TB.calibration_loglikelihood(
        fit.problem, fit.parameters; output=out)
    isapprox(sum(values(components_fitted)), total; atol=1e-10, rtol=1e-12) ||
        error("Likelihood components do not sum to the reported total")
    isapprox(total, fit.log_likelihood; atol=1e-6, rtol=1e-10) ||
        error("Fit likelihood differs from the shared likelihood components")

    component_names = collect(keys(components_fitted))
    CSV.write(joinpath(directory, "likelihood_components.csv"), DataFrame(
        component=String.(vcat(component_names, :total)),
        initial=Float64.(vcat(
            [getproperty(components_initial, k) for k in component_names],
            TB.calibration_loglikelihood(fit.problem, initial),
        )),
        fitted=Float64.(vcat(
            [getproperty(components_fitted, k) for k in component_names],
            total,
        )),
    ))

    CSV.write(joinpath(directory, "parameters.csv"), DataFrame(
        parameter=String.(collect(keys(fit.parameters))),
        initial=Float64.(getproperty.(Ref(initial), collect(keys(fit.parameters)))),
        fitted=Float64.(collect(values(fit.parameters))),
        free=[k in config.free for k in keys(fit.parameters)],
    ))

    annual_rows = NamedTuple[]
    for (j, year) in enumerate(out.years)
        total_output(name) = sum(@view getproperty(out, name)[:, j])
        population = total_output(:population)
        incidence = total_output(:incidence)
        notifications = total_output(:notifications)
        push!(annual_rows, (
            year,
            population,
            incidence,
            incidence_per_100k=1e5 * incidence / population,
            notifications,
            tb_deaths=total_output(:mortality),
            mortality_per_100k=1e5 * total_output(:mortality) / population,
            untreated_deaths=total_output(:untreated_mortality),
            treatment_deaths=total_output(:treatment_mortality),
            latent_pct=100 * total_output(:latent_prevalence) / population,
            active_pct=100 * total_output(:untreated_active_prevalence) / population,
            primary_infections=total_output(:primary_infections),
            reinfections=total_output(:reinfections),
            fast_fraction=incidence > 0 ? total_output(:fast_progression) / incidence : NaN,
            recurrent_fraction=notifications > 0 ?
                total_output(:recurrent_notifications) / notifications : NaN,
            pulmonary_fraction=notifications > 0 ?
                total_output(:pulmonary_notifications) / notifications : NaN,
        ))
    end
    CSV.write(joinpath(directory, "annual_diagnostics.csv"), DataFrame(annual_rows))
    CSV.write(joinpath(directory, "notification_fit.csv"),
        DataFrame(TB.notification_fit_rows(fit.problem, out)))

    parameters = TB.make_parameters(config.model, fit.parameters)
    CSV.write(joinpath(directory, "detection_diagnostics.csv"), DataFrame(
        year=[2013, 2019, 2023, 2024],
        reference_probability=[TB.detection_probability(parameters.detection, y)
            for y in (2013, 2019, 2023, 2024)],
        r_SP=fill(parameters.relative_detection[1], 4),
        r_SN=fill(parameters.relative_detection[2], 4),
        r_EP=fill(parameters.relative_detection[3], 4),
    ))
    return out
end

function _linked_value(value, distribution)
    lower, upper = minimum(distribution), maximum(distribution)
    if isfinite(lower) && !isfinite(upper)
        return log(value - lower)
    elseif !isfinite(lower) && isfinite(upper)
        return log(upper - value)
    elseif isfinite(lower) && isfinite(upper)
        return log((value - lower) / (upper - value))
    end
    return value
end

function _log_link_jacobian(value, distribution)
    lower, upper = minimum(distribution), maximum(distribution)
    if isfinite(lower) && !isfinite(upper)
        return log(value - lower)
    elseif !isfinite(lower) && isfinite(upper)
        return log(upper - value)
    elseif isfinite(lower) && isfinite(upper)
        return log(value - lower) + log(upper - value) - log(upper - lower)
    end
    return 0.0
end

function _mcmc_target_logdensity(config, theta; output=nothing)
    prior = config.problem.prior
    free_prior = sum(logpdf(getproperty(prior, name), getproperty(theta, name))
        for name in config.free)
    likelihood = TB.calibration_loglikelihood(
        config.problem, theta; output)
    jacobian = sum(_log_link_jacobian(
        getproperty(theta, name), getproperty(prior, name))
        for name in config.free)
    return free_prior + likelihood + jacobian
end

function _verify_inference_targets(config, theta, output)
    all_prior = TB.calibration_logprior(config.problem, theta)
    fixed_prior = sum(logpdf(getproperty(config.problem.prior, name),
        getproperty(theta, name))
        for name in keys(config.problem.prior) if !(name in config.free))
    transformed_target = _mcmc_target_logdensity(config, theta; output)
    expected = all_prior - fixed_prior +
        sum(_log_link_jacobian(getproperty(theta, name),
            getproperty(config.problem.prior, name)) for name in config.free) +
        TB.calibration_loglikelihood(config.problem, theta; output)
    isapprox(transformed_target, expected; atol=1e-10, rtol=1e-12) ||
        error("Turing target differs from the conditional posterior in linked coordinates")
    return transformed_target
end

function _linked_pilot_matrix(pilot, config)
    all(k -> k in propertynames(pilot), config.free) ||
        error("MCMC pilot is missing a free parameter")
    columns = [
        _linked_value.(pilot[!, k], getproperty(config.problem.prior, k))
        for k in config.free
    ]
    return hcat(columns...)
end

function _perturb_start(reference, config, rng; log_sd=0.15, logit_sd=0.2)
    values = map(config.free) do name
        value = getproperty(reference, name)
        distribution = getproperty(config.problem.prior, name)
        if isfinite(minimum(distribution)) && minimum(distribution) >= 0
            value * exp(log_sd * randn(rng))
        else
            value + logit_sd * randn(rng)
        end
    end
    return NamedTuple{config.free}(Tuple(values))
end

function _calibrate_mcmc(
    config;
    chains::Int,
    warmup::Int,
    samples::Int,
    prediction_draws::Int,
    seed::Int,
    directory,
    pilot_file,
)
    chains >= 2 || throw(ArgumentError("Use at least two chains"))
    warmup > 0 && samples > 0 ||
        throw(ArgumentError("Warmup and samples must be positive"))
    prediction_draws >= 0 ||
        throw(ArgumentError("prediction_draws must be nonnegative"))
    isfile(pilot_file) || error("MCMC pilot draws not found: $pilot_file")
    pilot = validate_kiribati_mcmc_provenance(config, pilot_file)

    mkpath(directory)
    free = config.free
    posterior = kiribati_six_parameter_posterior(
        config.problem, config.defaults, config.problem.prior)
    linked_pilot = _linked_pilot_matrix(pilot, config)
    proposal = (2.38 / sqrt(length(free))) * Matrix(cholesky(
        Symmetric(cov(linked_pilot; dims=1) + 1e-6I)).L)

    starts = Vector{typeof(config.starts.mcmc_map)}(undef, chains)
    for chain in 1:chains
        rng = MersenneTwister(seed + chain)
        starts[chain] = if chain == 1
            config.starts.mcmc_map
        elseif chain == 2
            config.starts.mcmc_mle
        else
            _perturb_start(config.starts.mcmc_map, config, rng)
        end
    end

    chain_tables = DataFrame[]
    sampled_chains = MCMCChains.Chains[]
    for chain in 1:chains
        println("Sampling chain $chain / $chains")
        sampler = Turing.externalsampler(
            AdvancedMH.RobustAdaptiveMetropolis(S=proposal))
        chain_rng = MersenneTwister(seed + 100chain)
        result = Turing.sample(
            chain_rng, posterior, sampler, samples;
            num_warmup=warmup,
            discard_initial=warmup,
            initial_params=Turing.InitFromParams(starts[chain]),
            chain_type=MCMCChains.Chains,
            check_model=false,
            progress=true,
        )
        push!(sampled_chains, result)
        values = Array(result[:, collect(free), :])[:, :, 1]
        table = DataFrame(values, collect(free))
        insertcols!(table, 1, :iteration => 1:nrow(table))
        insertcols!(table, 1, :chain => fill(chain, nrow(table)))
        CSV.write(joinpath(directory, "chain_$(chain).csv"), table)
        push!(chain_tables, table)
    end

    combined = reduce(vcat, chain_tables)
    CSV.write(joinpath(directory, "posterior_draws.csv"), combined)

    CSV.write(joinpath(directory, "prior_parameters.csv"), DataFrame([
        (
            parameter=String(k),
            distribution=String(nameof(typeof(getproperty(config.problem.prior, k)))),
            param1=params(getproperty(config.problem.prior, k))[1],
            param2=params(getproperty(config.problem.prior, k))[2],
            median=median(getproperty(config.problem.prior, k)),
            q025=quantile(getproperty(config.problem.prior, k), 0.025),
            q975=quantile(getproperty(config.problem.prior, k), 0.975),
        ) for k in free
    ]))
    CSV.write(joinpath(directory, "fixed_parameters.csv"), DataFrame([
        (parameter=String(k), value=v)
        for (k, v) in pairs(config.defaults) if !(k in free)
    ]))

    write_kiribati_run_metadata(
        joinpath(directory, "run_metadata.csv"), config;
        method=:mcmc,
        seed,
        chains,
        warmup,
        samples,
        prediction_draws,
        sampler="AdvancedMH.RobustAdaptiveMetropolis",
        initial_values=string(config.starts.mcmc_map, " | ", config.starts.mcmc_mle),
        start_scheme="chain 1 historical MAP start; chain 2 historical MLE start; remaining chains perturbed MAP starts",
        parameterization="prior-support link; one-sided log, finite-interval logit, unbounded identity",
        converged="not_assessed",
        pilot_file=relpath(pilot_file, config.root),
    )
    CSV.write(joinpath(directory, "run_configuration.csv"), DataFrame(
        nchains=[chains], warmup=[warmup], samples_per_chain=[samples],
        posterior_predictions=[prediction_draws], seed=[seed],
        sampler=["RobustAdaptiveMetropolis"],
        julia_version=[string(VERSION)],
        git_commit=[readchomp(`git -C $(config.root) rev-parse HEAD`)],
        git_dirty=[!isempty(readchomp(`git -C $(config.root) status --porcelain`))],
    ))

    try
        all_chains = MCMCChains.chainscat(sampled_chains...)
        open(joinpath(directory, "mcmc_diagnostics.txt"), "w") do io
            show(io, MIME("text/plain"), MCMCChains.describe(all_chains))
            println(io)
        end
    catch err
        @warn "Could not combine chains for diagnostics" exception=(err, catch_backtrace())
    end

    if prediction_draws > 0
        rng = MersenneTwister(seed + 999)
        cfr_posterior = TB.treatment_cfr_posterior(
            config.problem.treatment_deaths,
            config.problem.prior.treatment_cfr)
        selected = rand(rng, 1:nrow(combined),
            min(prediction_draws, nrow(combined)))
        rows = NamedTuple[]
        for (index, row_id) in enumerate(selected)
            row = combined[row_id, :]
            values = NamedTuple{free}(Tuple(Float64(row[k]) for k in free))
            theta = merge(config.defaults, values,
                (treatment_cfr=rand(rng, cfr_posterior),))
            out = TB.predict(config.problem, theta; variables=(
                :population, :incidence, :notifications, :mortality,
                :latent_prevalence, :untreated_active_prevalence,
                :recurrent_notifications, :pulmonary_notifications,
            ))
            for year in (2013, 2019, 2023, 2024)
                j = findfirst(==(year), out.years)
                isnothing(j) && continue
                total(name) = sum(@view getproperty(out, name)[:, j])
                population = total(:population)
                notifications = total(:notifications)
                push!(rows, (
                    draw_index=row_id, chain=Int(row.chain), year,
                    incidence_per_100k=1e5 * total(:incidence) / population,
                    mortality_per_100k=1e5 * total(:mortality) / population,
                    notifications,
                    latent_pct=100 * total(:latent_prevalence) / population,
                    active_pct=100 * total(:untreated_active_prevalence) / population,
                    recurrent_fraction=notifications > 0 ?
                        total(:recurrent_notifications) / notifications : NaN,
                    pulmonary_fraction=notifications > 0 ?
                        total(:pulmonary_notifications) / notifications : NaN,
                    treatment_cfr=theta.treatment_cfr,
                ))
            end
            index % 25 == 0 && println("Posterior predictions: $index / $prediction_draws")
        end
        CSV.write(joinpath(directory, "posterior_epidemiology.csv"), DataFrame(rows))
    end
    return (chains=sampled_chains, draws=combined, directory)
end

function calibrate(
    method::Symbol=:map;
    seed::Int=20261125,
    iterations=nothing,
    starts::Int=1,
    optimizer::Symbol=:nelder_mead,
    chains::Int=4,
    warmup::Int=1500,
    samples::Int=2500,
    prediction_draws::Int=200,
    output_dir=nothing,
    pilot_file=joinpath(@__DIR__, "..", "..", "results", "DoddExtended",
        "six_parameter_turing", "posterior_draws.csv"),
)
    method in (:map, :mle, :mcmc) ||
        throw(ArgumentError("method must be :map, :mle or :mcmc"))
    config = kiribati_calibration_configuration()
    default_directory = joinpath(config.root, "results", "DoddExtended",
        method == :mcmc ? "six_parameter_turing" : "six_parameter_$(method)")
    directory = isnothing(output_dir) ? default_directory : output_dir

    if method == :mcmc
        return _calibrate_mcmc(
            config; chains, warmup, samples, prediction_draws, seed,
            directory, pilot_file)
    end

    max_iterations = isnothing(iterations) ?
        (method == :map ? 500 : 1000) : Int(iterations)
    initial = merge(config.defaults,
        method == :map ? config.starts.map : config.starts.mle)
    println("DoddExtended $(uppercase(String(method)))")
    println("Free parameters: ", join(string.(config.free), ", "))
    println("Fixed parameters: ", length(keys(config.fixed)))
    println("Solver: ", config.settings.solver,
        "; quadrature order: ", config.settings.quadrature_order)

    fit = method == :map ? TB.fit_map(
        config.problem;
        fixed=config.fixed,
        initial,
        optimizer,
        iterations=max_iterations,
        nstarts=starts,
        rng=MersenneTwister(seed),
    ) : TB.fit_mle(
        config.problem;
        fixed=config.fixed,
        initial,
        optimizer,
        iterations=max_iterations,
        nstarts=starts,
        rng=MersenneTwister(seed),
    )
    _calibration_outputs!(fit, config, initial, directory)
    write_kiribati_run_metadata(
        joinpath(directory, "run_metadata.csv"), config;
        method,
        seed,
        optimizer,
        iterations=max_iterations,
        starts,
        initial_values=join(("$k=$(getproperty(initial, k))" for k in config.free), ";"),
        converged=fit.converged,
        log_likelihood=fit.log_likelihood,
        log_prior=fit isa TB.MAPFit ? fit.log_prior : "not evaluated",
        log_posterior=fit isa TB.MAPFit ? fit.log_posterior : "not evaluated",
    )
    println("Converged: ", fit.converged)
    println("Log likelihood: ", fit.log_likelihood)
    fit isa TB.MAPFit && println("Log posterior: ", fit.log_posterior)
    println("Saved results to $directory")
    return fit
end
