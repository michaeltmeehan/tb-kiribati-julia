# Compact deterministic DoddExtended numerical baseline.
# Run from repository root: julia --project scripts/DoddExtended/regression_baseline.jl
# Set TB_BASELINE_WRITE=1 to refresh test/reference/doddextended_baseline.csv.

using TBKiribatiJulia
using CSV, DataFrames, Statistics
using Distributions: Normal, truncated, median

const TB = TBKiribatiJulia
include(joinpath(@__DIR__, "..", "common", "kiribati_setup.jl"))

setup = setup_dodd_analysis(
    start_year=1970, end_year=2026, output_years=2013:2024)
presentation = TB.load_kiribati_presentation(
    setup.surveillance_dir; years=2007:2012)
model = TB.DoddExtendedTBModel(
    setup.contact, presentation.presentation; reinfection=true)

national = filter(r -> 1980 <= r.year <= 2025,
    setup.surveillance.national_notifications)
observations = TB.combine_notification_observations(
    setup.age_observations, national;
    n_age_groups=length(setup.age_labels), start_year=1970, end_year=2026)
recurrence = TB.RecurrentTBObservation(
    filter(r -> 1996 <= r.year <= 2024,
        setup.surveillance.recurrent_notifications), national)
site = TB.SiteTBObservation(filter(
    r -> 1970 <= r.year < 2026, setup.surveillance.site_notifications))
treatment_deaths = TB.TreatmentDeathObservation(filter(
    r -> 2012 <= r.year <= 2023, setup.surveillance.treatment_outcomes))
observation_model = TB.AnnualRandomEffectNB2Observation(
    truncated(Normal(0.0, 0.3), 0.0, Inf),
    truncated(Normal(0.0, 0.3), 0.0, Inf); quadrature_order=40)
problem = TB.CalibrationProblem(
    model, setup.demography, observations;
    start_year=1970, end_year=2026, age_breaks=setup.age_breaks,
    observation_model, recurrence, site, treatment_deaths,
    solver=TB.Tsit5())

defaults = merge(
    map(median, problem.prior), TB.extended_fixed_parameters(),
    (detection_trend=0.0, sigma_obs=0.30, tau_year=0.18,
     treatment_cfr=median(TB.treatment_cfr_posterior(
         treatment_deaths, problem.prior.treatment_cfr))))
map_initial = merge(defaults, (
    beta=11.0, Lambda0=0.005, nu=0.0145, omega=0.0045,
    detection_logitK=-0.4, r_SP=2.5))
map_fitted = merge(defaults, (
    beta=11.083100052186053, Lambda0=0.006388075016402226,
    nu=0.015042640952944072, omega=0.001931288744499195,
    detection_logitK=0.003597719375054389, r_SP=3.4972488201925516))
parameter_sets = (("prior_median", defaults),
                  ("map_initial", map_initial),
                  ("map_fitted", map_fitted))
milestones = (1970, 1980, 2000, 2013, 2019, 2023, 2024, 2025)
years = sort(unique(vcat([o.year for o in observations],
    [r.year for r in recurrence.rows],
    [r.year for r in site.rows], collect(milestones))))
variables = (:population, :incidence, :notifications, :mortality,
    :untreated_mortality, :treatment_mortality, :recurrent_notifications,
    :pulmonary_notifications, :extrapulmonary_notifications,
    :latent_prevalence, :untreated_active_prevalence)
rows = NamedTuple[]

for (set_name, theta) in parameter_sets
    params = TB.make_parameters(model, TB.model_draw(problem, theta))
    initial = TB.initial_state(model, params, setup.demography; year=1970)
    output = TB.predict(problem, theta; variables, years)
    ll = (
        notifications=TB.notification_loglikelihood(
            observation_model, observations, output, setup.age_breaks, theta),
        recurrence=TB.recurrence_loglikelihood(recurrence, output),
        site=TB.site_loglikelihood(site, output),
        treatment_deaths=TB.treatment_death_loglikelihood(treatment_deaths, theta))
    total_ll = sum(values(ll))
    lp = TB.calibration_logprior(problem, theta)
    for y in milestones
        j = findfirst(==(y), output.years)
        pop = sum(@view output.population[:, j])
        inc = sum(@view output.incidence[:, j])
        deaths = sum(@view output.mortality[:, j])
        annual_values = (
            (:population, pop), (:incidence, inc),
            (:notifications, sum(@view output.notifications[:, j])),
            (:mortality, deaths), (:incidence_rate, 1e5 * inc / pop),
            (:mortality_rate, 1e5 * deaths / pop))
        for (metric, value) in annual_values
            push!(rows, (set=set_name, kind="annual", key=string(y, ".", metric), value=value))
        end
        if y == 2023
            for (group, label) in enumerate(setup.age_labels)
                push!(rows, (set=set_name, kind="age_notification",
                    key=label, value=output.notifications[group, j]))
            end
        end
    end
    summary = (initial_population=sum(initial[1:TB.DE.R:end]),
        initial_state_l1=sum(abs, initial),
        ll_notifications=ll.notifications, ll_recurrence=ll.recurrence,
        ll_site=ll.site, ll_treatment_deaths=ll.treatment_deaths,
        ll_joint=total_ll, logprior=lp, logposterior=total_ll+lp,
        parameter_beta=theta.beta, parameter_Lambda0=theta.Lambda0,
        parameter_nu=theta.nu, parameter_omega=theta.omega,
        parameter_detection_logitK=theta.detection_logitK,
        parameter_r_SP=theta.r_SP, parameter_treatment_cfr=theta.treatment_cfr,
        parameter_detection_2023=TB.detection_probability(params.detection, 2023),
        parameter_epsilon_age25=params.epsilon[26],
        parameter_kappa_age25=params.kappa[26])
    for (name, value) in pairs(summary)
        push!(rows, (set=set_name, kind="summary", key=string(name), value=Float64(value)))
    end

    projection = TB.project_scenarios(
        model, params, setup.demographic_data; u0=initial,
        start_year=2025, end_year=2050,
        solver=TB.Tsit5())
    annual_projection = TB.summarise_projections(
        projection, 2025:2050)
    contrasts = TB.compare_projections(annual_projection)
    for scenario in (:fixed, :growth_only, :projected)
        result = only(filter(r -> r.scenario == scenario && r.year == 2050,
            annual_projection))
        for metric in (:population, :incidence, :notifications, :mortality,
            :incidence_rate, :mortality_rate)
            push!(rows, (set=set_name, kind="projection",
                key=string(scenario, ".2050.", metric),
                value=Float64(getproperty(result, metric))))
        end
    end
    for effect in (:population_growth, :demographic_composition, :combined_demography),
        metric in (:population, :incidence, :mortality_rate)
        contrast = only(filter(r -> r.year == 2050 && r.effect == effect &&
            r.variable == metric, contrasts))
        push!(rows, (set=set_name, kind="contrast",
            key=string(effect, ".2050.", metric, ".difference"),
            value=Float64(contrast.difference)))
        push!(rows, (set=set_name, kind="contrast",
            key=string(effect, ".2050.", metric, ".ratio"),
            value=Float64(contrast.ratio)))
    end
end

reference_path = joinpath(@__DIR__, "..", "..", "test", "reference",
    "doddextended_baseline.csv")
actual = DataFrame(rows)
if get(ENV, "TB_BASELINE_WRITE", "0") == "1"
    mkpath(dirname(reference_path))
    CSV.write(reference_path, actual)
    println("Wrote ", reference_path)
else
    reference = CSV.read(reference_path, DataFrame)
    actual = sort(actual, [:set, :kind, :key])
    reference = sort(reference, [:set, :kind, :key])
    actual[:, [:set, :kind, :key]] == reference[:, [:set, :kind, :key]] ||
        error("Baseline rows differ; inspect before refreshing reference")
    tolerances = (annual=1e-7, age_notification=1e-7,
        summary=1e-8, projection=1e-5, contrast=1e-5)
    failures = filter(eachrow(actual)) do row
        expected = only(reference.value[(reference.set .== row.set) .&
            (reference.kind .== row.kind) .& (reference.key .== row.key)])
        isfinite(row.value) == isfinite(expected) || return true
        isfinite(row.value) || return false
        atol = getproperty(tolerances, Symbol(row.kind))
        !isapprox(row.value, expected; atol, rtol=1e-8)
    end
    isempty(failures) || error("$(length(failures)) numerical baseline mismatches")
    println("DoddExtended baseline passed: ", nrow(actual), " values")
end
