# Posterior epidemiology implementation for `scripts/predictive.jl`.
#
# This is deterministic epidemiological uncertainty conditional on parameter
# draws, NOT posterior predictive replication of surveillance counts.
# WHO incidence/mortality estimates are not used in model fitting or prediction.

using TBKiribatiJulia
using CSV, DataFrames, Random, Statistics

function run_posterior_predictive(; draws=500, seed=20261125,
        year_start=2000, year_end=2025, input_file=nothing, output_dir=nothing)
    TB = TBKiribatiJulia
    calibration = kiribati_calibration_configuration()
    free = calibration.free
    ndraws = Int(draws)
    report_start = Int(year_start)
    report_end = Int(year_end)
    ndraws > 0 || error("TB_POST_NDRAWS must be positive")
    report_start <= report_end || error("Invalid reporting years")

    root = normpath(joinpath(@__DIR__, "..", ".."))
    input_file = isnothing(input_file) ? joinpath(root, "results", "DoddExtended",
        "six_parameter_turing", "posterior_draws.csv") : input_file
    outdir = isnothing(output_dir) ? joinpath(root, "results", "DoddExtended",
        "posterior_epidemiology") : output_dir
    isfile(input_file) || error("MCMC draws not found: $input_file")
    mkpath(outdir)

    draws = validate_kiribati_mcmc_provenance(calibration, input_file)
    source_metadata = CSV.read(joinpath(dirname(input_file), "run_metadata.csv"), DataFrame)
    source_status = Dict(String(r.key) =>
        (ismissing(r.value) ? "" : string(r.value)) for r in eachrow(source_metadata))
    source_convergence = get(source_status, "converged", "not_assessed")
    source_samples = get(source_status, "samples", "unknown")
    source_warmup = get(source_status, "warmup", "unknown")
    required_cols = (:chain, free...)
    missing_cols = filter(k -> !(k in propertynames(draws)), required_cols)
    isempty(missing_cols) || error("Missing posterior columns: $missing_cols")
    all(k -> all(isfinite, draws[!, k]), free) || error("Nonfinite posterior parameters")
    all(k -> all(x -> x > 0, draws[!, k]),
        (:beta, :Lambda0, :nu, :omega, :r_SP)) ||
        error("Posterior sample contains nonpositive rate/multiplier")

    # Even allocation over the chains, random sampling WITHOUT replacement.
    # Row positions are retained for reproducibility and joint outcome analysis.
    rng = MersenneTwister(seed)
    chain_ids = sort(unique(draws.chain))
    nchain = length(chain_ids)
    nchain >= 2 || error("Expected multiple MCMC chains")
    quotient, remainder = divrem(ndraws, nchain)
    selected_rows = Int[]
    for (i, chain_id) in enumerate(chain_ids)
        ix = findall(==(chain_id), draws.chain)
        n = quotient + (i <= remainder ? 1 : 0)
        n <= length(ix) || error("Requested $n draws from chain $chain_id, but only $(length(ix)) exist")
        append!(selected_rows, ix[randperm(rng, length(ix))[1:n]])
    end
    shuffle!(rng, selected_rows)
    println("\nDoddExtended posterior epidemiology")
    println("Source: $input_file")
    println("Posterior draws: $(length(selected_rows)), across $nchain chains")
    println("Reporting years: $report_start:$report_end")

    # Identical epidemiological model, surveillance setup, fixed parameters,
    # observation model and solver as the validated six-parameter MAP/MLE.
    setup = calibration.setup
    model = calibration.model
    problem = calibration.problem
    defaults = calibration.defaults
    cfr_posterior = TB.treatment_cfr_posterior(
        problem.treatment_deaths, problem.prior.treatment_cfr)

    println("Fixed treatment CFR: ", defaults.treatment_cfr)

    @assert isapprox(
        defaults.treatment_cfr,
        0.0610605;
        atol=1e-7,
    )

    map_dir = joinpath(root, "results", "DoddExtended", "six_parameter_map")
    map_fit = load_kiribati_calibration_parameters(calibration, map_dir)
    println("Validated fitted MAP artifact and likelihood components: $map_dir")

    prediction_vars = (
        :population, :incidence, :notifications, :mortality,
        :untreated_mortality, :treatment_mortality,
        :recurrent_notifications, :pulmonary_notifications,
        :extrapulmonary_notifications,
        :latent_prevalence, :untreated_active_prevalence,
        :primary_infections, :reinfections,
        :fast_progression, :slow_progression, :relapse,
    )

    # Collect rows in long format so posterior intervals can be calculated
    # separately for each outcome/year or age-group/year.
    annual_rows = NamedTuple[]
    age_rows = NamedTuple[]
    failure_rows = NamedTuple[]
    selected_parameters = NamedTuple[]

    for (number, row_id) in enumerate(selected_rows)
        r = draws[row_id, :]
        pars = NamedTuple{free}(Tuple(Float64(r[k]) for k in free))
        theta = merge(
            defaults,
            pars,
            (treatment_cfr=rand(rng, cfr_posterior),),
        )
        chain_id = Int(r.chain)
        iteration_id = :iteration in propertynames(draws) ? Int(r.iteration) : row_id
        try
            pred = TB.predict(problem, theta; variables=prediction_vars)
            # Extract annual rates and prevalence. These are latent model
            # outcomes, not NB2 replicated notification counts.
            for (j, year) in enumerate(pred.years)
                report_start <= year <= report_end || continue
                total(k) = sum(@view getproperty(pred, k)[:, j])
                population = total(:population)
                incidence = total(:incidence)
                notif = total(:notifications)
                deaths = total(:mortality)
                population > 0 || error("Nonpositive population in year $year")
                push!(annual_rows, (
                    draw_id=number, source_row=row_id,
                    chain=chain_id, iteration=iteration_id, year=year,
                    population=population,
                    incidence=incidence,
                    incidence_per_100k=1e5 * incidence/population,
                    notifications=notif,
                    tb_deaths=deaths,
                    mortality_per_100k=1e5 * deaths/population,
                    untreated_deaths=total(:untreated_mortality),
                    treatment_deaths=total(:treatment_mortality),
                    latent_pct=100 * total(:latent_prevalence)/population,
                    active_pct=100 * total(:untreated_active_prevalence)/population,
                    recurrent_fraction=notif > 0 ?
                                       total(:recurrent_notifications)/notif : NaN,
                    pulmonary_fraction=notif > 0 ?
                                       total(:pulmonary_notifications)/notif : NaN,
                    beta=pars.beta, Lambda0=pars.Lambda0,
                    nu=pars.nu, omega=pars.omega,
                    detection_logitK=pars.detection_logitK,
                    r_SP=pars.r_SP,
                    treatment_cfr=theta.treatment_cfr,
                ))
            end

            # Existing utility returns EXACT surveillance age groups, including
            # the combined 0-14 category in 2024. No invented age rebinning.
            age_fit = TB.notification_fit_rows(problem, pred)
            for a in age_fit
                report_start <= a.year <= report_end || continue
                a.age_group == "all" && continue
                push!(age_rows, (
                    draw_id=number, source_row=row_id,
                    chain=chain_id, year=Int(a.year),
                    age_group=String(a.age_group),
                    observed=Float64(a.observed),
                    expected=Float64(a.expected),
                ))
            end
            push!(
                selected_parameters,
                merge(
                    (
                        draw_id=number,
                        source_row=row_id,
                        chain=chain_id,
                        iteration=iteration_id,
                        source_mcmc_convergence=source_convergence,
                        source_mcmc_samples_per_chain=source_samples,
                        source_mcmc_warmup=source_warmup,
                    ),
                    pars,
                    (treatment_cfr=theta.treatment_cfr,),
                ),
            )
        catch err
            push!(failure_rows, (
                draw_id=number, source_row=row_id,
                chain=chain_id, error=sprint(showerror, err)))
            @warn "Posterior prediction failed for draw $number" error=sprint(showerror, err)
        end
        if number % 25 == 0 || number == length(selected_rows)
            println("Processed $number / $(length(selected_rows)) draws")
        end
    end

    CSV.write(joinpath(outdir, "failed_draws.csv"),
        isempty(failure_rows) ? DataFrame(draw_id=Int[], source_row=Int[], chain=Int[], error=String[]) : DataFrame(failure_rows))
    isempty(selected_parameters) && error("All posterior prediction evaluations failed")
    if !isempty(failure_rows)
        @warn "Posterior predictions failed for $(length(failure_rows)) draws; inspect failed_draws.csv. Missing draws can bias intervals."
    end

    annual = DataFrame(annual_rows)
    age = DataFrame(age_rows)
    CSV.write(joinpath(outdir, "selected_draws.csv"), DataFrame(selected_parameters))
    CSV.write(joinpath(outdir, "annual_draws.csv"), annual)
    CSV.write(joinpath(outdir, "age_notification_draws.csv"), age)

    # Quantile summaries of posterior parameter uncertainty propagated through
    # the deterministic system. No stochastic surveillance NB2 noise is added.
    annual_metrics = (
        :incidence, :incidence_per_100k, :notifications,
        :tb_deaths, :mortality_per_100k,
        :untreated_deaths, :treatment_deaths,
        :latent_pct, :active_pct,
        :recurrent_fraction, :pulmonary_fraction,
    )
    annual_summary = NamedTuple[]
    for group in groupby(annual, :year), metric in annual_metrics
        vals = filter(isfinite, Float64.(group[!, metric]))
        isempty(vals) && continue
        q = quantile(vals, [0.025, 0.5, 0.975])
        push!(annual_summary, (
            year=Int(first(group.year)), metric=String(metric),
            n=length(vals), q025=q[1], median=q[2], q975=q[3],
        ))
    end
    CSV.write(joinpath(outdir, "annual_summary.csv"),
        DataFrame(annual_summary))

    age_summary = NamedTuple[]
    if nrow(age) > 0
        for group in groupby(age, [:year, :age_group])
            q = quantile(group.expected, [0.025, 0.5, 0.975])
            push!(age_summary, (
                year=Int(first(group.year)),
                age_group=String(first(group.age_group)),
                observed=Float64(first(group.observed)),
                n=nrow(group), q025=q[1], median=q[2], q975=q[3],
            ))
        end
    end
    CSV.write(joinpath(outdir, "age_notification_summary.csv"),
        isempty(age_summary) ? DataFrame(year=Int[], age_group=String[], observed=Float64[], n=Int[], q025=Float64[], median=Float64[], q975=Float64[]) : DataFrame(age_summary))

    println("\n2023 posterior epidemiological predictions")
    summary_df = DataFrame(annual_summary)
    preview = filter(r -> r.year == 2023 && r.metric in (
        "incidence_per_100k", "notifications", "mortality_per_100k",
        "latent_pct", "active_pct", "recurrent_fraction",
        "pulmonary_fraction"), summary_df)
    show(stdout, MIME("text/plain"), preview; allrows=true)
    println("\n\nSaved to: $outdir")
    println("Files: selected_draws.csv, annual_draws.csv, annual_summary.csv,")
    println("       age_notification_draws.csv, age_notification_summary.csv,")
    println("       failed_draws.csv")
    println("Intervals quantify parameter uncertainty conditional on fixed natural history and model structure.")
    return (annual=annual, age=age, summary=DataFrame(annual_summary),
        age_summary=DataFrame(age_summary), output_dir=outdir)
end
