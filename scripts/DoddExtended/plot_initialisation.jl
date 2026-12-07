using TBKiribatiJulia
using CSV, DataFrames
using Statistics
using CairoMakie

include(joinpath(
    @__DIR__, "..", "common", "kiribati_setup.jl"
))

let
    TB = TBKiribatiJulia
    DE = TB.DoddExtendedStates

    root = normpath(joinpath(@__DIR__, "..", ".."))
    year = 1970

    calibration_dir = joinpath(
        root, "results", "DoddExtended",
        "six_parameter_turing"
    )

    output_dir = joinpath(
        root, "results", "DoddExtended",
        "initialisation"
    )

    mkpath(output_dir)

    # --------------------------------------------------
    # Construct the epidemiological model
    # --------------------------------------------------

    setup = setup_dodd_analysis(
        start_year=year,
        end_year=2026,
        output_years=2013:2024,
    )

    presentation = TB.load_kiribati_presentation(
        setup.surveillance_dir;
        years=2007:2012,
    )

    model = TB.DoddExtendedTBModel(
        setup.contact,
        presentation.presentation;
        reinfection=true,
    )

    # --------------------------------------------------
    # Load calibrated parameter values
    # --------------------------------------------------

    posterior = CSV.read(
        joinpath(calibration_dir, "posterior_draws.csv"),
        DataFrame,
    )

    free = (
        :beta,
        :Lambda0,
        :nu,
        :omega,
        :detection_logitK,
        :r_SP,
    )

    fitted = NamedTuple{free}(
        Tuple(median(posterior[!, k]) for k in free)
    )

    defaults = merge(
        map(median, TB.priors(model)),
        TB.extended_fixed_parameters(),
        (detection_trend=0.0,),
    )

    # Prefer the fixed parameters recorded during calibration

    fixed_file = joinpath(
        calibration_dir, "fixed_parameters.csv"
    )

    if isfile(fixed_file)
        fixed_table = CSV.read(fixed_file, DataFrame)

        fixed = (; (
            Symbol(r.parameter) => (
                r.value isa Real ?
                Float64(r.value) :
                parse(Float64, r.value)
            )
            for r in eachrow(fixed_table)
            if Symbol(r.parameter) in keys(defaults)
        )...)

        defaults = merge(defaults, fixed)
    else
        @warn "Using current fixed parameter definitions"
    end

    theta = merge(defaults, fitted)

    params = TB.make_parameters(model, theta)

    # --------------------------------------------------
    # Generate initial epidemiological population
    # --------------------------------------------------

    u0 = TB.initial_state(
        model,
        params,
        setup.demography;
        year,
    )

    layout = TB.state_layout(model)

    nages = layout.nages
    stride = TB.nstates(layout)

    U = reshape(u0, stride, nages)

    data = DataFrame(
        age=collect(0:(nages-1)),
        susceptible=U[DE.S, :],
        early_latent=
        U[DE.E0, :] .+ U[DE.E1, :],
        late_latent=
        U[DE.L0, :] .+ U[DE.L1, :],
        smear_positive=
        U[DE.I0SP, :] .+ U[DE.I1SP, :],
        smear_negative=
        U[DE.I0SN, :] .+ U[DE.I1SN, :],
        extrapulmonary=
        U[DE.I0EP, :] .+ U[DE.I1EP, :],
        treatment=U[DE.T, :],
        recovered=U[DE.R, :],
    )

    data.active =
        data.smear_positive .+
            data.smear_negative .+
            data.extrapulmonary

    data.population =
        data.susceptible .+
            data.early_latent .+
            data.late_latent .+
            data.active .+
            data.treatment .+
            data.recovered

    # Verify conservation of the living population

    population = TB.get_population(
        setup.demography, year
    )

    @assert isapprox(
        data.population,
        population;
        rtol=1e-10,
    )

    CSV.write(
        joinpath(output_dir, "initial_population.csv"),
        data,
    )

    # --------------------------------------------------
    # Figure 1: Initial population composition
    # --------------------------------------------------

    fig_composition = TB.plot_population_composition(
        data,
        [
            :susceptible,
            :early_latent,
            :late_latent,
            :active,
            :treatment,
            :recovered,
        ];
        labels=Dict(
            :susceptible => "Susceptible",
            :early_latent => "Early latent",
            :late_latent => "Late latent",
            :active => "Active TB",
            :treatment => "Treatment",
            :recovered => "Recovered",
        ),
        colors=[
            :lightgrey,
            :gold,
            :orange,
            :firebrick,
            :steelblue,
            :seagreen,
        ],
        title="Initial population composition ($year)",
    )

    # --------------------------------------------------
    # Figure 2: Initial active TB prevalence
    # --------------------------------------------------

    fig_prevalence = TB.plot_compartment_prevalence(
        data,
        [
            :active,
            :smear_positive,
            :smear_negative,
            :extrapulmonary,
        ];
        labels=Dict(
            :active => "Total untreated active TB",
            :smear_positive => "Smear-positive",
            :smear_negative => "Smear-negative",
            :extrapulmonary => "Extrapulmonary",
        ),
        title="Initial active TB prevalence ($year)",
    )

    # --------------------------------------------------
    # Save figures
    # --------------------------------------------------

    for (name, fig) in (
        ("initial_composition", fig_composition),
        ("initial_prevalence", fig_prevalence),
    )
        display(fig)

        save(
            joinpath(output_dir, "$name.png"),
            fig;
            px_per_unit=3,
        )

        save(joinpath(output_dir, "$name.svg"), fig)
    end

    # --------------------------------------------------
    # National initialisation summary
    # --------------------------------------------------

    compartments = [
        :susceptible,
        :early_latent,
        :late_latent,
        :active,
        :treatment,
        :recovered,
    ]

    summary = DataFrame(
        compartment=String.(compartments),
        population=[
            sum(data[!, c]) for c in compartments
        ],
    )

    summary.percent =
        100 .* summary.population ./ sum(data.population)

    display(summary)

    CSV.write(
        joinpath(output_dir, "initial_summary.csv"),
        summary,
    )

    println("Initial FOI: ", theta.Lambda0)
    println("Saved to: ", output_dir)
end