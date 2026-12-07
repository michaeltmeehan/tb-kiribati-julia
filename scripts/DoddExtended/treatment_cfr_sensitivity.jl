using TBKiribatiJulia
using CSV, DataFrames, Random
using Distributions: Beta, Normal, median, quantile, truncated
import Distributions
using Optim

let
    TB = TBKiribatiJulia

    start_year, end_year = 1970, 2026

    root = normpath(joinpath(@__DIR__, "..", ".."))

    result_dir = joinpath(
        root, "results", "DoddExtended",
        "treatment_cfr_sensitivity",
    )

    mkpath(result_dir)

    # --------------------------------------------------
    # 1. Reproduce existing calibration configuration
    # --------------------------------------------------

    include(joinpath(
        @__DIR__, "..", "common", "kiribati_setup.jl"
    ))

    setup = setup_dodd_analysis(
        start_year=start_year,
        end_year=end_year,
        output_years=2013:2024,
    )

    pres = TB.load_kiribati_presentation(
        setup.surveillance_dir;
        years=2007:2012,
    )

    model = TB.DoddExtendedTBModel(
        setup.contact,
        pres.presentation;
        reinfection=true,
    )

    national = filter(
        r -> 1980 <= r.year <= 2025,
        setup.surveillance.national_notifications,
    )

    notifications = TB.combine_notification_observations(
        setup.age_observations, national;
        n_age_groups=length(setup.age_labels),
        start_year,
        end_year,
    )

    recurrence = TB.RecurrentTBObservation(
        filter(
            r -> 1996 <= r.year <= 2024,
            setup.surveillance.recurrent_notifications,
        ),
        national,
    )

    site = TB.SiteTBObservation(
        filter(
            r -> start_year <= r.year < end_year,
            setup.surveillance.site_notifications,
        ),
    )

    deaths = TB.TreatmentDeathObservation(
        filter(
            r -> 2012 <= r.year <= 2023,
            setup.surveillance.treatment_outcomes,
        ),
    )

    obs_model = TB.AnnualRandomEffectNB2Observation(
        truncated(Normal(0.0, 0.3), 0.0, Inf),
        truncated(Normal(0.0, 0.3), 0.0, Inf);
        quadrature_order=40,
    )

    problem = TB.CalibrationProblem(
        model, setup.demography, notifications;
        start_year,
        end_year,
        age_breaks=setup.age_breaks,
        observation_model=obs_model,
        recurrence,
        site,
        treatment_deaths=deaths,
        solver=TB.Tsit5(),
    )

    free = (
        :beta,
        :Lambda0,
        :nu,
        :omega,
        :detection_logitK,
        :r_SP,
    )

    # --------------------------------------------------
    # 2. Load existing MAP estimates
    # --------------------------------------------------

    baseline_file = joinpath(
        root, "results", "DoddExtended",
        "six_parameter_map", "parameters.csv",
    )

    baseline = CSV.read(baseline_file, DataFrame)

    theta_A = NamedTuple(
        Symbol(r.parameter) => Float64(r.fitted)
        for r in eachrow(baseline)
    )

    @assert all(
        k -> haskey(theta_A, k),
        keys(problem.prior),
    )

    q_old = theta_A.treatment_cfr

    # --------------------------------------------------
    # 3. Independent treatment mortality calibration
    # --------------------------------------------------

    D = sum(r.died for r in deaths.rows)
    N = sum(r.cohort_size for r in deaths.rows)

    @assert deaths.background_hazard == 0.0

    prior = problem.prior.treatment_cfr
    alpha, beta_prior = Distributions.params(prior)

    posterior = Beta(
        alpha + D,
        beta_prior + N - D,
    )

    q_mle = D / N
    q_new = median(posterior)

    cfr_summary = DataFrame(
        deaths=[D],
        cohort_size=[N],
        previous_cfr=[q_old],
        mle=[q_mle],
        posterior_median=[q_new],
        lower_95=[quantile(posterior, 0.025)],
        upper_95=[quantile(posterior, 0.975)],
    )

    println("\nTREATMENT CFR CALIBRATION")
    display(cfr_summary)

    CSV.write(
        joinpath(result_dir, "cfr_summary.csv"),
        cfr_summary,
    )

    theta_B = merge(
        theta_A,
        (treatment_cfr=q_new,),
    )

    # --------------------------------------------------
    # 4. Likelihood decomposition
    # --------------------------------------------------

    function components(theta; output=nothing)

        out = isnothing(output) ?
              TB.predict(problem, theta) : output

        ll_N = TB.notification_loglikelihood(
            problem.observation_model,
            problem.observations,
            out,
            problem.age_breaks,
            theta,
        )

        ll_R = TB.recurrence_loglikelihood(
            problem.recurrence, out,
        )

        ll_P = TB.site_loglikelihood(
            problem.site, out,
        )

        ll_D = TB.treatment_death_loglikelihood(
            problem.treatment_deaths, theta,
        )

        ll_epi = ll_N + ll_R + ll_P

        return (
            notifications=ll_N,
            recurrence=ll_R,
            pulmonary=ll_P,
            treatment_deaths=ll_D,
            epidemiological=ll_epi,
            total=ll_epi + ll_D,
        )
    end

    println("\nSCENARIO A: BASELINE")
    ll_A = components(theta_A)
    println(ll_A)

    println("\nSCENARIO B: UPDATED FIXED CFR")
    ll_B = components(theta_B)
    println(ll_B)

    # --------------------------------------------------
    # 5. Fixed-parameter CFR sensitivity profile
    # --------------------------------------------------

    profile_rows = NamedTuple[]

    q_grid = sort(unique(vcat(
        collect(range(0.01, 0.10; length=41)),
        q_old,
        q_new,
    )))

    for q in q_grid

        theta = merge(
            theta_A,
            (treatment_cfr=q,),
        )

        ll = components(theta)

        push!(profile_rows, (
            treatment_cfr=q,
            ll...,
            delta_epidemiological=
            ll.epidemiological - ll_A.epidemiological,
            delta_total=ll.total - ll_A.total,
        ))
    end

    profile = DataFrame(profile_rows)

    CSV.write(
        joinpath(result_dir, "cfr_profile.csv"),
        profile,
    )

    # --------------------------------------------------
    # 6. Scenario C: recalibrate six free parameters
    # --------------------------------------------------

    fixed_names = Tuple(
        k for k in keys(theta_B)
              if !(k in free)
    )

    fixed = NamedTuple{fixed_names}(
        Tuple(
            getproperty(theta_B, k)
            for k in fixed_names
        )
    )

    println("\nSCENARIO C: RECALIBRATION")

    fit = TB.fit_map(
        problem;
        fixed,
        initial=theta_B,
        optimizer=:nelder_mead,
        nstarts=1,
        iterations=1500,
        rng=MersenneTwister(20261207),
    )

    theta_C = fit.parameters
    ll_C = components(theta_C)

    println("Converged: ", fit.converged)
    println("Iterations: ", Optim.iterations(fit.optim_result))
    println(ll_C)

    CSV.write(
        joinpath(result_dir, "optimisation.csv"),
        DataFrame(
            converged=[fit.converged],
            iterations=[Optim.iterations(fit.optim_result)],
            logposterior=[fit.log_posterior],
        ),
    )

    # --------------------------------------------------
    # 7. Compare likelihoods
    # --------------------------------------------------

    likelihoods = DataFrame([
        (
            component=String(k),
            baseline=getproperty(ll_A, k),
            updated=getproperty(ll_B, k),
            recalibrated=getproperty(ll_C, k),
            change_B_A=getproperty(ll_B, k) -
                getproperty(ll_A, k),
            change_C_B=getproperty(ll_C, k) -
                getproperty(ll_B, k),
        )
        for k in keys(ll_A)
    ])

    println("\nLIKELIHOOD COMPARISON")
    display(likelihoods)

    CSV.write(
        joinpath(result_dir, "likelihood_comparison.csv"),
        likelihoods,
    )

    # --------------------------------------------------
    # 8. Compare parameter estimates
    # --------------------------------------------------

    parameters = DataFrame([
        (
            parameter=String(k),
            baseline=getproperty(theta_A, k),
            updated=getproperty(theta_B, k),
            recalibrated=getproperty(theta_C, k),
            absolute_change=getproperty(theta_C, k) -
                getproperty(theta_A, k),
            relative_change_pct=
            iszero(getproperty(theta_A, k)) ? NaN :
            100 * (
                getproperty(theta_C, k) /
                    getproperty(theta_A, k) - 1
            ),
        )
        for k in (free..., :treatment_cfr)
    ])

    println("\nPARAMETER COMPARISON")
    display(parameters)

    CSV.write(
        joinpath(result_dir, "parameter_comparison.csv"),
        parameters,
    )

    # --------------------------------------------------
    # 9. Epidemiological comparisons
    # --------------------------------------------------

    variables = (
        :population,
        :incidence,
        :notifications,
        :mortality,
        :untreated_mortality,
        :treatment_mortality,
        :recurrent_notifications,
        :pulmonary_notifications,
        :latent_prevalence,
        :untreated_active_prevalence,
        :reinfections,
        :relapse,
    )

    annual_rows = NamedTuple[]

    scenarios = (
        ("A_baseline", theta_A),
        ("B_updated_cfr", theta_B),
        ("C_recalibrated", theta_C),
    )

    for (scenario, theta) in scenarios

        out = TB.predict(
            problem, theta;
            variables,
            years=start_year:(end_year-1),
        )

        for (j, year) in enumerate(out.years)

            total(k) = sum(getproperty(out, k)[:, j])

            pop = total(:population)
            notif = total(:notifications)

            push!(annual_rows, (
                scenario=scenario,
                year=year,
                treatment_cfr=theta.treatment_cfr,
                population=pop,
                incidence=total(:incidence),
                notifications=notif,
                mortality=total(:mortality),
                untreated_deaths=total(:untreated_mortality),
                treatment_deaths=total(:treatment_mortality),
                incidence_per_100k=
                1e5 * total(:incidence) / pop,
                mortality_per_100k=
                1e5 * total(:mortality) / pop,
                recurrent_fraction=
                notif > 0 ?
                total(:recurrent_notifications) / notif : NaN,
                pulmonary_fraction=
                notif > 0 ?
                total(:pulmonary_notifications) / notif : NaN,
                latent_prevalence=total(:latent_prevalence),
                active_prevalence=
                total(:untreated_active_prevalence),
                reinfections=total(:reinfections),
                relapse=total(:relapse),
            ))
        end
    end

    annual = DataFrame(annual_rows)

    CSV.write(
        joinpath(result_dir, "annual_comparison.csv"),
        annual,
    )

    println("\n2024 EPIDEMIOLOGICAL COMPARISON")

    display(select(
        filter(r -> r.year == 2024, annual),
        :scenario,
        :incidence,
        :notifications,
        :mortality,
        :untreated_deaths,
        :treatment_deaths,
        :recurrent_fraction,
    ))

    println("\nResults saved to: ", result_dir)

    if !fit.converged
        @warn "MAP optimisation did not converge; treat scenario C as provisional."
    end
end