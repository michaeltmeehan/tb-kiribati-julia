using CSV, DataFrames
using Plots

let
    root = normpath(joinpath(@__DIR__, "..", ".."))

    result_dir = joinpath(
        root, "results", "DoddExtended",
        "treatment_cfr_sensitivity",
    )

    figures = joinpath(result_dir, "figures")
    mkpath(figures)

    profile = CSV.read(
        joinpath(result_dir, "cfr_profile.csv"),
        DataFrame,
    )

    cfr = CSV.read(
        joinpath(result_dir, "cfr_summary.csv"),
        DataFrame,
    )[1, :]

    annual = CSV.read(
        joinpath(result_dir, "annual_comparison.csv"),
        DataFrame,
    )

    # --------------------------------------------------
    # Likelihood sensitivity
    # --------------------------------------------------

    panels = []

    for (variable, heading) in (
        (:notifications, "Notifications"),
        (:recurrence, "Recurrent notifications"),
        (:pulmonary, "Pulmonary notifications"),
        (:treatment_deaths, "Treatment cohort deaths"),
        (:epidemiological, "Excluding treatment deaths"),
        (:total, "Combined likelihood"),
    )

        y = profile[!, variable]

        p = plot(
            100 .* profile.treatment_cfr,
            y .- maximum(y);
            title=heading,
            xlabel="Treatment CFR (%)",
            ylabel="Relative log-likelihood",
            linewidth=2,
            legend=false,
        )

        vline!(
            p, [100 * cfr.previous_cfr];
            linestyle=:dash,
            color=:red,
        )

        vline!(
            p, [100 * cfr.posterior_median];
            linestyle=:dash,
            color=:green,
        )

        push!(panels, p)
    end

    p = plot(
        panels...;
        layout=(2, 3),
        size=(1300, 750),
        dpi=180,
    )

    savefig(p, joinpath(figures, "likelihood_profile.png"))

    # --------------------------------------------------
    # Epidemiological trajectories
    # --------------------------------------------------

    panels = []

    labels = Dict(
        "A_baseline" => "Baseline",
        "B_updated_cfr" => "Updated CFR",
        "C_recalibrated" => "Recalibrated",
    )

    for (variable, heading, scale) in (
        (:incidence, "TB incidence", 1.0),
        (:notifications, "TB notifications", 1.0),
        (:mortality, "Total TB deaths", 1.0),
        (:treatment_deaths, "Treatment deaths", 1.0),
        (:untreated_deaths, "Untreated deaths", 1.0),
        (:recurrent_fraction, "Recurrent notifications (%)", 100.0),
    )

        p = plot(
            title=heading,
            xlabel="Year",
            legend=variable == :incidence ? :topleft : false,
        )

        for scenario in unique(annual.scenario)

            df = filter(
                r -> r.scenario == scenario &&
                     r.year >= 1980,
                annual,
            )

            plot!(
                p,
                df.year,
                scale .* df[!, variable];
                label=labels[scenario],
                linewidth=2,
                linestyle=scenario == "A_baseline" ?
                          :solid :
                          scenario == "B_updated_cfr" ?
                          :dash : :dot,
            )
        end

        push!(panels, p)
    end

    p = plot(
        panels...;
        layout=(2, 3),
        size=(1300, 750),
        dpi=180,
    )

    savefig(
        p,
        joinpath(figures, "epidemiological_comparison.png"),
    )

    display(p)
end