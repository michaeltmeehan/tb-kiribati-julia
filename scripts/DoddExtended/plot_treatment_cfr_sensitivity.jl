using CSV, DataFrames, CairoMakie

let
    root = normpath(joinpath(@__DIR__, "..", ".."))
    result_dir = joinpath(root, "results", "DoddExtended", "treatment_cfr_sensitivity")
    figures = get(ENV, "TB_FIGURE_DIR", joinpath(result_dir, "figures"))
    mkpath(figures)

    profile = CSV.read(joinpath(result_dir, "cfr_profile.csv"), DataFrame)
    cfr = CSV.read(joinpath(result_dir, "cfr_summary.csv"), DataFrame)[1, :]
    annual = CSV.read(joinpath(result_dir, "annual_comparison.csv"), DataFrame)

    likelihoods = (
        (:notifications, "Notifications"),
        (:recurrence, "Recurrent notifications"),
        (:pulmonary, "Pulmonary notifications"),
        (:treatment_deaths, "Treatment cohort deaths"),
        (:epidemiological, "Excluding treatment deaths"),
        (:total, "Combined likelihood"),
    )
    profile_figure = Figure(size=(1300, 750))
    for (i, (variable, heading)) in enumerate(likelihoods)
        axis = Axis(profile_figure[cld(i, 3), mod1(i, 3)];
            title=heading, xlabel="Treatment CFR (%)",
            ylabel="Relative log likelihood")
        values = profile[!, variable]
        lines!(axis, 100 .* profile.treatment_cfr, values .- maximum(values);
            linewidth=2)
        vlines!(axis, [100 * cfr.previous_cfr]; color=:red, linestyle=:dash,
            label="Previous CFR")
        vlines!(axis, [100 * cfr.posterior_median]; color=:green, linestyle=:dash,
            label="Posterior median")
        i == 1 && axislegend(axis; position=:lb, framevisible=false)
    end
    save(joinpath(figures, "likelihood_profile.png"), profile_figure; px_per_unit=2)

    labels = Dict("A_baseline" => "Baseline", "B_updated_cfr" => "Updated CFR",
        "C_recalibrated" => "Recalibrated")
    outcomes = (
        (:incidence, "TB incidence", 1.0),
        (:notifications, "TB notifications", 1.0),
        (:mortality, "Total TB deaths", 1.0),
        (:treatment_deaths, "Treatment deaths", 1.0),
        (:untreated_deaths, "Untreated deaths", 1.0),
        (:recurrent_fraction, "Recurrent notifications (%)", 100.0),
    )
    trajectory_figure = Figure(size=(1300, 750))
    for (i, (variable, heading, scale)) in enumerate(outcomes)
        axis = Axis(trajectory_figure[cld(i, 3), mod1(i, 3)];
            title=heading, xlabel="Year")
        for scenario in unique(annual.scenario)
            df = sort(filter(r -> r.scenario == scenario && r.year >= 1980, annual), :year)
            lines!(axis, df.year, scale .* df[!, variable];
                label=labels[scenario], linewidth=2,
                linestyle=scenario == "A_baseline" ? :solid :
                    scenario == "B_updated_cfr" ? :dash : :dot)
        end
        i == 1 && axislegend(axis; position=:lt, framevisible=false)
    end
    save(joinpath(figures, "epidemiological_comparison.png"), trajectory_figure;
        px_per_unit=2)
    display(trajectory_figure)
end
