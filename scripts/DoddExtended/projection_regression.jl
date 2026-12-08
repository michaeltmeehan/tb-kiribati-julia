# Authoritative deterministic projection regression using the committed MAP.
# Run from the repository root: julia --project scripts/DoddExtended/projection_regression.jl

using TBKiribatiJulia
using CSV, DataFrames, Statistics
using Distributions: median
using SciMLBase: successful_retcode

const TB = TBKiribatiJulia
include(joinpath(@__DIR__, "..", "common", "kiribati_calibration.jl"))

function authoritative_projection_rows(config)
    reference = CSV.read(joinpath(config.root, "test", "reference",
        "calibration_fit_reference.csv"), DataFrame)
    selected = filter(r -> r.method == "map", reference)
    parameters = Dict(Symbol(r.name) => Float64(r.value)
        for r in eachrow(filter(r -> r.kind == "parameter", selected)))
    all(k -> haskey(parameters, k), config.free) ||
        error("Calibration reference does not contain all six MAP parameters")
    theta = merge(config.defaults,
        NamedTuple{config.free}(Tuple(parameters[k] for k in config.free)))
    components = TB.calibration_likelihood_components(config.problem, theta)
    saved_components = Dict(Symbol(r.name) => Float64(r.value)
        for r in eachrow(filter(r -> r.kind == "likelihood", selected)))
    for name in keys(components)
        isapprox(getproperty(components, name), saved_components[name]; atol=1e-6, rtol=1e-10) ||
            error("MAP $name likelihood differs from the committed full-precision reference")
    end
    isapprox(sum(values(components)), saved_components[:total]; atol=1e-6, rtol=1e-10) ||
        error("MAP total likelihood differs from the committed full-precision reference")
    cfr = median(TB.treatment_cfr_posterior(
        config.problem.treatment_deaths, config.problem.prior.treatment_cfr))
    theta = merge(theta, (treatment_cfr=cfr,))
    params = TB.make_parameters(config.model, TB.model_draw(config.problem, theta))

    # Reproduce the maintained projection's cohort-initialised 1970 state and
    # simulate it through 2025, including the 2024 -> 2025 callback.
    historical = TB.prepare_simulation(config.model, config.setup.demography;
        start_year=1970, end_year=2025, solver=TB.Tsit5())
    solution = TB.simulate(historical, params)
    successful_retcode(solution) || error("Historical ODE failed: $(solution.retcode)")
    isapprox(solution.t[end], 2025.0; atol=1e-7) || error("Historical run did not end in 2025")
    u0 = copy(solution.u[end])
    layout = TB.state_layout(config.model)
    stride = TB.nstates(layout)
    living = [sum(u0[(a-1)*stride+c] for c in 1:layout.nepi) for a in 1:layout.nages]
    wpp2025 = TB.get_population(config.setup.demography, 2025)
    isapprox(living, wpp2025; rtol=1e-6, atol=1e-6) ||
        error("2025 historical age population does not match WPP2024")

    variables = (:population, :incidence, :notifications, :mortality,
        :latent_prevalence, :active_prevalence)
    years = 2025:2050
    results = TB.project_scenarios(config.model, params,
        config.setup.demographic_data; u0, start_year=2025, end_year=2050,
        variables, solver=TB.Tsit5())
    for (scenario, result) in pairs(results)
        successful_retcode(result.solution) || error("$scenario projection failed")
        isapprox(result.solution.u[1], u0; rtol=1e-10, atol=1e-8) ||
            error("$scenario did not use the common 2025 state")
    end

    national = TB.summarise_projections(results, years)
    effects = TB.compare_projections(national)
    cumulative = copy(national)
    sort!(cumulative, [:scenario, :year])
    for variable in (:incidence, :notifications, :mortality)
        cumulative[!, variable] = Float64[sum(
            national[(national.scenario .== row.scenario) .& (national.year .<= row.year), variable])
            for row in eachrow(cumulative)]
    end
    cumulative_effects = TB.compare_projections(cumulative;
        variables=(:incidence, :notifications, :mortality))

    rows = NamedTuple[]
    push!(rows, (kind="initial", key="living_population_total",
        value=sum(living)))
    push!(rows, (kind="initial", key="wpp_population_total",
        value=sum(wpp2025)))
    push!(rows, (kind="initial", key="maximum_age_population_error",
        value=maximum(abs.(living .- wpp2025))))
    push!(rows, (kind="initial", key="state_l1",
        value=sum(abs, u0)))

    for row in eachrow(national), variable in propertynames(national)
        variable in (:scenario, :parameter_draw, :demographic_draw, :year) && continue
        push!(rows, (kind="annual", key="$(row.scenario).$(row.year).$(variable)",
            value=Float64(getproperty(row, variable))))
    end
    for row in eachrow(cumulative), variable in (:incidence, :notifications, :mortality)
        push!(rows, (kind="cumulative", key="$(row.scenario).$(row.year).$(variable)",
            value=Float64(getproperty(row, variable))))
    end
    for row in eachrow(effects), variable in (:difference, :ratio, :percentage_change)
        value = getproperty(row, variable)
        ismissing(value) && continue
        push!(rows, (kind="contrast", key="$(row.effect).$(row.year).$(row.variable).$(variable)",
            value=Float64(value)))
    end
    for row in eachrow(cumulative_effects), variable in (:difference, :ratio, :percentage_change)
        value = getproperty(row, variable)
        ismissing(value) && continue
        push!(rows, (kind="cumulative_contrast",
            key="$(row.effect).$(row.year).$(row.variable).$(variable)",
            value=Float64(value)))
    end

    band_edges = (0, 5, 15, 25, 35, 45, 55, 65, 96)
    band_names = ("0-4", "5-14", "15-24", "25-34", "35-44",
        "45-54", "55-64", "65+")
    for (scenario, result) in pairs(results), year in years, (b, label) in enumerate(band_names)
        yi = findfirst(==(year), result.outputs.years)
        ages = (band_edges[b]+1):band_edges[b+1]
        for variable in (:population, :incidence, :notifications, :mortality)
            value = sum(getproperty(result.outputs, variable)[ages, yi])
            push!(rows, (kind="age_band", key="$(scenario).$(year).$(label).$(variable)",
                value=Float64(value)))
        end
    end
    for (scenario, result) in pairs(results), year in years, age in 0:(layout.nages-1)
        yi = findfirst(==(year), result.outputs.years)
        for variable in (:population, :incidence, :notifications, :mortality,
                :latent_prevalence, :active_prevalence)
            value = getproperty(result.outputs, variable)[age+1, yi]
            push!(rows, (kind="age", key="$(scenario).$(year).$(age).$(variable)",
                value=Float64(value)))
        end
    end

    return DataFrame(rows)
end

function run_authoritative_projection_regression(; write=false)
    config = kiribati_calibration_configuration()
    actual = sort(authoritative_projection_rows(config), [:kind, :key])
    path = joinpath(config.root, "test", "reference", "authoritative_projection.csv")
    if write
        isfile(path) && error("Refusing to overwrite existing projection reference: $path")
        CSV.write(path, actual)
        println("Created new authoritative projection reference with $(nrow(actual)) values")
        return actual
    end

    reference = sort(CSV.read(path, DataFrame), [:kind, :key])
    actual[:, [:kind, :key]] == reference[:, [:kind, :key]] ||
        error("Authoritative projection regression rows differ")
    tolerance = Dict("initial" => (1e-6, 1e-10), "annual" => (1e-5, 1e-9),
        "cumulative" => (1e-5, 1e-9), "contrast" => (1e-5, 1e-9),
        "cumulative_contrast" => (1e-5, 1e-9), "age_band" => (1e-5, 1e-9),
        "age" => (1e-5, 1e-9))
    failures = String[]
    for i in eachindex(actual.value)
        atol, rtol = tolerance[actual.kind[i]]
        isapprox(actual.value[i], reference.value[i]; atol, rtol) ||
            push!(failures, "$(actual.kind[i])/$(actual.key[i])")
    end
    isempty(failures) || error("$(length(failures)) authoritative projection mismatches: $(first(failures))")
    println("Authoritative projection regression passed: $(nrow(actual)) values")
    println("2025 living population matches WPP by age; all scenarios share one 2025+ epidemiological state")
    return actual
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_authoritative_projection_regression(; write=get(ENV, "TB_PROJECTION_REFERENCE_WRITE", "0") == "1")
end
