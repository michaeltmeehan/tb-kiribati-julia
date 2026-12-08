using TBKiribatiJulia
using CSV, DataFrames
using Distributions: median, params
using OrdinaryDiffEq: Tsit5

include(joinpath(@__DIR__, "kiribati_setup.jl"))
include(joinpath(@__DIR__, "observation_models.jl"))

function kiribati_calibration_configuration(;
    quadrature_order::Int=40,
    solver=Tsit5(),
    abstol::Real=1e-8,
    reltol::Real=1e-6,
    sigma_sd::Real=0.3,
    tau_sd::Real=0.3,
    detection_trend::Real=0.0,
    sigma_obs::Real=0.30,
    tau_year::Real=0.18,
    treatment_cfr=nothing,
)
    root = normpath(joinpath(@__DIR__, "..", ".."))
    start_year, end_year = 1970, 2026
    output_years = 2013:2024
    free = (:beta, :Lambda0, :nu, :omega, :detection_logitK, :r_SP)

    setup = setup_kiribati_data(
        start_year=start_year,
        end_year=end_year,
        output_years=output_years,
    )
    model = TBKiribatiJulia.DoddExtendedTBModel(
        setup.contact, setup.presentation.presentation; reinfection=true)

    national = filter(
        r -> 1980 <= r.year <= 2025,
        setup.surveillance.national_notifications,
    )
    notifications = TBKiribatiJulia.combine_notification_observations(
        setup.age_observations, national;
        n_age_groups=length(setup.age_labels),
        start_year,
        end_year,
    )
    recurrence = TBKiribatiJulia.RecurrentTBObservation(
        filter(r -> 1996 <= r.year <= 2024,
            setup.surveillance.recurrent_notifications), national)
    site = TBKiribatiJulia.SiteTBObservation(filter(
        r -> start_year <= r.year < end_year,
        setup.surveillance.site_notifications,
    ))
    treatment_deaths = TBKiribatiJulia.TreatmentDeathObservation(filter(
        r -> 2012 <= r.year <= 2023,
        setup.surveillance.treatment_outcomes,
    ))

    observation_model = kiribati_observation_model(
        ;
        sigma_sd=sigma_sd,
        tau_sd=tau_sd,
        quadrature_order,
    )
    problem = TBKiribatiJulia.CalibrationProblem(
        model, setup.demography, notifications;
        start_year,
        end_year,
        age_breaks=setup.age_breaks,
        observation_model,
        recurrence,
        site,
        treatment_deaths,
        solver,
        abstol,
        reltol,
    )

    cfr_posterior = TBKiribatiJulia.treatment_cfr_posterior(
        problem.treatment_deaths, problem.prior.treatment_cfr)
    fixed_treatment_cfr = isnothing(treatment_cfr) ?
        median(cfr_posterior) : treatment_cfr
    defaults = merge(
        map(median, problem.prior),
        TBKiribatiJulia.extended_fixed_parameters(),
        (
            detection_trend,
            sigma_obs,
            tau_year,
            treatment_cfr=fixed_treatment_cfr,
        ),
    )

    all(k -> haskey(problem.prior, k), free) ||
        error("Calibration free parameters lack priors: $free")
    all(k -> haskey(defaults, k), keys(problem.prior)) ||
        error("Calibration defaults do not cover all prior parameters")

    fixed_names = Tuple(k for k in keys(problem.prior) if !(k in free))
    fixed = NamedTuple{fixed_names}(
        Tuple(getproperty(defaults, k) for k in fixed_names))

    starts = (
        map=(
            beta=11.0,
            Lambda0=0.005,
            nu=0.0145,
            omega=0.0045,
            detection_logitK=-0.4,
            r_SP=2.5,
        ),
        mle=(
            beta=10.985230913865225,
            Lambda0=0.006339206566999288,
            nu=0.015186477942370179,
            omega=0.0018303349840744073,
            detection_logitK=-0.002478460182136632,
            r_SP=3.488980445181244,
        ),
        mcmc_map=(
            beta=10.985230913865225,
            Lambda0=0.006339206566999288,
            nu=0.015186477942370179,
            omega=0.0018303349840744073,
            detection_logitK=-0.002478460182136632,
            r_SP=3.488980445181244,
        ),
        mcmc_mle=(
            beta=40.59102290208189,
            Lambda0=0.006126310967807153,
            nu=0.010180990698442803,
            omega=0.0011736289238244793,
            detection_logitK=0.9273526508798575,
            r_SP=9.920039617699409,
        ),
    )

    settings = (
        start_year,
        end_year,
        output_years,
        observation_years=(age=output_years, national=1980:2025,
            recurrence=1996:2024, site=start_year:(end_year-1),
            treatment_deaths=2012:2023),
        presentation_years=2007:2012,
        age_breaks=setup.age_breaks,
        quadrature_order,
        sigma_sd,
        tau_sd,
        detection_trend,
        sigma_obs,
        tau_year,
        solver=string(nameof(typeof(solver))),
        abstol,
        reltol,
        treatment_cfr=defaults.treatment_cfr,
        treatment_cfr_source=isnothing(treatment_cfr) ?
            "treatment-death posterior median" : "explicit override",
    )

    return (; root, setup, model, problem, free, fixed, defaults,
        starts, settings)
end

function kiribati_data_revision(config)
    repo = config.root
    revision = try
        readchomp(`git -C $repo rev-parse HEAD:data/processed`)
    catch
        "unavailable"
    end
    dirty = try
        !isempty(readchomp(`git -C $repo status --porcelain -- data/processed`))
    catch
        missing
    end
    return (revision, dirty)
end

function write_kiribati_run_metadata(
    path,
    config;
    method,
    seed,
    optimizer="",
    iterations="",
    starts="",
    initial_values="",
    start_scheme="",
    chains="",
    warmup="",
    samples="",
    prediction_draws="",
    sampler="",
    parameterization="",
    converged="",
    log_likelihood="",
    log_prior="",
    log_posterior="",
    pilot_file="",
)
    repo = config.root
    source_commit = try
        readchomp(`git -C $repo rev-parse HEAD`)
    catch
        "unknown"
    end
    source_dirty = try
        !isempty(readchomp(`git -C $repo status --porcelain`))
    catch
        missing
    end
    data_revision, data_dirty = kiribati_data_revision(config)

    settings = config.settings
    fields = (
        method=method,
        free_parameters=join(string.(config.free), ","),
        fixed_parameters=join(
            ("$k=$(getproperty(config.fixed, k))" for k in keys(config.fixed)), ";"),
        prior_configuration=join(
            ("$k=$(getproperty(config.problem.prior, k))" for k in keys(config.problem.prior)), ";"),
        start_year=settings.start_year,
        end_year=settings.end_year,
        notification_age_years=first(settings.observation_years.age):last(settings.observation_years.age),
        national_notification_years=settings.observation_years.national,
        recurrence_years=settings.observation_years.recurrence,
        site_years=settings.observation_years.site,
        treatment_death_years=settings.observation_years.treatment_deaths,
        presentation_years=settings.presentation_years,
        age_breaks=join(settings.age_breaks, ","),
        sigma_sd=settings.sigma_sd,
        tau_sd=settings.tau_sd,
        sigma_obs=settings.sigma_obs,
        tau_year=settings.tau_year,
        detection_trend=settings.detection_trend,
        treatment_cfr=settings.treatment_cfr,
        treatment_cfr_source=settings.treatment_cfr_source,
        quadrature_order=settings.quadrature_order,
        solver=settings.solver,
        abstol=settings.abstol,
        reltol=settings.reltol,
        seed,
        optimizer,
        iterations,
        starts,
        initial_values,
        start_scheme,
        chains,
        warmup,
        samples,
        sampler,
        parameterization,
        converged,
        log_likelihood,
        log_prior,
        log_posterior,
        pilot_file,
        data_identifier="data/processed @ $data_revision",
        data_dirty,
        julia_version=string(VERSION),
        source_commit,
        source_dirty,
    )
    CSV.write(path, DataFrame(
        key=string.(collect(keys(fields))),
        value=string.(collect(values(fields))),
    ))
    return path
end

function load_kiribati_calibration_parameters(config, directory; method=:map)
    metadata_path = joinpath(directory, "run_metadata.csv")
    isfile(metadata_path) || error(
        "Calibration results in $directory have no run_metadata.csv. " *
        "Rerun calibrate(:$(method)) with this checkout to create compatible results.")
    rows = CSV.read(metadata_path, DataFrame)
    metadata = Dict(String(r.key) =>
        (ismissing(r.value) ? "" : string(r.value)) for r in eachrow(rows))
    data_revision, data_dirty = kiribati_data_revision(config)
    expected = (
        method=String(method),
        free_parameters=join(string.(config.free), ","),
        start_year=string(config.settings.start_year),
        end_year=string(config.settings.end_year),
        quadrature_order=string(config.settings.quadrature_order),
        treatment_cfr=string(config.settings.treatment_cfr),
        sigma_sd=string(config.settings.sigma_sd),
        tau_sd=string(config.settings.tau_sd),
        sigma_obs=string(config.settings.sigma_obs),
        tau_year=string(config.settings.tau_year),
        data_identifier="data/processed @ $data_revision",
        data_dirty=string(data_dirty),
        solver=config.settings.solver,
        abstol=string(config.settings.abstol),
        reltol=string(config.settings.reltol),
    )
    for (key, value) in pairs(expected)
        get(metadata, String(key), "") == value ||
            error("Calibration result metadata disagrees on $key")
    end

    parameters_path = joinpath(directory, "parameters.csv")
    components_path = joinpath(directory, "likelihood_components.csv")
    isfile(parameters_path) || error("Calibration parameters missing: $parameters_path")
    isfile(components_path) || error("Calibration likelihood components missing: $components_path")
    parameters = CSV.read(parameters_path, DataFrame)
    all(c -> c in propertynames(parameters), (:parameter, :fitted, :free)) ||
        error("Calibration parameter file is missing required columns")
    length(unique(parameters.parameter)) == nrow(parameters) ||
        error("Calibration parameter file contains duplicate names")

    names = Symbol.(parameters.parameter)
    all(k -> k in names, keys(config.defaults)) ||
        error("Calibration result lacks parameters required by this configuration")
    declared_free = Tuple(Symbol.(parameters.parameter[parameters.free .== true]))
    declared_free == config.free ||
        error("Calibration free-parameter specification does not match")

    parameter_values = Dict(names .=> Float64.(parameters.fitted))
    for k in keys(config.defaults)
        if !(k in config.free)
            isapprox(parameter_values[k], getproperty(config.defaults, k); atol=1e-12, rtol=1e-12) ||
                error("Calibration fixed value for $k differs from shared configuration")
        end
    end
    free_values = NamedTuple{config.free}(
        Tuple(parameter_values[k] for k in config.free))
    theta = merge(config.defaults, free_values)

    saved = CSV.read(components_path, DataFrame)
    all(c -> c in propertynames(saved), (:component, :fitted)) ||
        error("Calibration likelihood-component file is malformed")
    stored = Dict(Symbol.(saved.component) .=> Float64.(saved.fitted))
    calculated = TBKiribatiJulia.calibration_likelihood_components(
        config.problem, theta)
    for name in keys(calculated)
        haskey(stored, name) || error("Stored calibration lacks $name component")
        isapprox(stored[name], getproperty(calculated, name); atol=1e-6, rtol=1e-10) ||
            error("Stored $name likelihood does not match its fitted parameters/configuration")
    end
    haskey(stored, :total) || error("Stored calibration lacks total likelihood")
    total = TBKiribatiJulia.calibration_loglikelihood(config.problem, theta)
    isapprox(stored[:total], total; atol=1e-6, rtol=1e-10) ||
        error("Stored total likelihood does not match its fitted parameters/configuration")
    isapprox(sum(values(calculated)), total; atol=1e-10, rtol=1e-12) ||
        error("Likelihood components do not sum to the total")

    return theta
end

function validate_kiribati_mcmc_provenance(config, draws_file)
    directory = dirname(draws_file)
    prior_path = joinpath(directory, "prior_parameters.csv")
    fixed_path = joinpath(directory, "fixed_parameters.csv")
    isfile(prior_path) && isfile(fixed_path) ||
        error("MCMC pilot requires prior and fixed-parameter provenance files")

    priors = CSV.read(prior_path, DataFrame)
    Tuple(Symbol.(priors.parameter)) == config.free ||
        error("MCMC pilot free-parameter priors do not match the shared configuration")
    for name in config.free
        distribution = getproperty(config.problem.prior, name)
        row = only(eachrow(filter(r -> Symbol(r.parameter) == name, priors)))
        prior_params = params(distribution)
        isapprox(row.param1, prior_params[1]; atol=1e-12, rtol=1e-12) &&
            isapprox(row.param2, prior_params[2]; atol=1e-12, rtol=1e-12) ||
            error("MCMC pilot prior for $name does not match")
    end

    fixed_table = CSV.read(fixed_path, DataFrame)
    fixed_values = Dict(Symbol.(fixed_table.parameter) .=> Float64.(fixed_table.value))
    for name in keys(config.defaults)
        if !(name in config.free)
            haskey(fixed_values, name) ||
                error("MCMC pilot lacks fixed parameter $name")
            isapprox(fixed_values[name], getproperty(config.defaults, name);
                atol=1e-12, rtol=1e-12) ||
                error("MCMC pilot fixed value for $name does not match")
        end
    end

    metadata_path = joinpath(directory, "run_metadata.csv")
    isfile(metadata_path) || error(
        "MCMC draws in $directory have no run_metadata.csv. " *
        "Generate a compatible chain with calibrate(:mcmc).")
    if isfile(metadata_path)
        rows = CSV.read(metadata_path, DataFrame)
        metadata = Dict(String(r.key) =>
            (ismissing(r.value) ? "" : string(r.value)) for r in eachrow(rows))
        data_revision, data_dirty = kiribati_data_revision(config)
        expected = (
            method="mcmc",
            free_parameters=join(string.(config.free), ","),
            start_year=string(config.settings.start_year),
            end_year=string(config.settings.end_year),
            quadrature_order=string(config.settings.quadrature_order),
            treatment_cfr=string(config.settings.treatment_cfr),
            sigma_sd=string(config.settings.sigma_sd),
            tau_sd=string(config.settings.tau_sd),
            sigma_obs=string(config.settings.sigma_obs),
            tau_year=string(config.settings.tau_year),
            data_identifier="data/processed @ $data_revision",
            data_dirty=string(data_dirty),
            solver=config.settings.solver,
            abstol=string(config.settings.abstol),
            reltol=string(config.settings.reltol),
        )
        for (key, value) in pairs(expected)
            get(metadata, String(key), "") == value ||
                error("MCMC pilot metadata disagrees on $key")
        end
    end
    draws = CSV.read(draws_file, DataFrame)
    all(k -> k in propertynames(draws), (:chain, :iteration, config.free...)) ||
        error("MCMC draw file is missing required columns")
    all(k -> all(isfinite, draws[!, k]), config.free) ||
        error("MCMC draw file contains nonfinite parameter values")
    return draws
end
