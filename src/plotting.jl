using CairoMakie

"""Plot predicted and observed national notification totals."""
function plot_calibration_national(
    fit::AbstractCalibrationFit;
    diagnostics=calibration_diagnostics(fit),
)
    fig = Figure(size=(850, 480))
    ax = Axis(fig[1, 1], xlabel="Year", ylabel="Annual notifications",
        title="MAP calibration: national notifications")
    rows = diagnostics.national
    lines!(ax, [r.year for r in rows], [r.expected for r in rows],
        color=:steelblue, linewidth=2, label="Model")
    scatter!(ax, [r.year for r in rows], [r.observed for r in rows],
        color=:black, label="Observed")
    axislegend(ax, position=:lt)
    return fig
end


"""Age-group notification fit, including combined age groups."""
function plot_calibration_by_age(
    fit::AbstractCalibrationFit;
    diagnostics=calibration_diagnostics(fit),
)
    labels = unique([
        r.age_group for r in diagnostics.age
                        if r.age_group != "all"
    ])

    fig = Figure(size=(1100, 350 * cld(length(labels), 3)))

    for (k, label) in enumerate(labels)
        # Select and sort observations for this age group.
        group = [
            r for r in diagnostics.age
                  if r.age_group == label
        ]
        sort!(group, by=r -> r.year)

        group_years = [r.year for r in group]

        ax = Axis(
            fig[cld(k, 3), mod1(k, 3)],
            title=label,
            xlabel="Year",
            ylabel="Notifications",
        )

        lines!(
            ax,
            group_years,
            [r.expected for r in group],
            color=:steelblue,
            linewidth=2,
        )

        scatter!(
            ax,
            group_years,
            [r.observed for r in group],
            color=:black,
        )

        xlims!(
            ax,
            minimum(group_years) - 0.5,
            maximum(group_years) + 0.5,
        )
    end

    return fig
end


using CairoMakie
using DataFrames

const PROJECTION_SCENARIOS = (
    :fixed,
    :growth_only,
    :projected,
)

const PROJECTION_LABELS = (
    fixed="Fixed population",
    growth_only="Population growth only",
    projected="Full demographic projection",
)

const PROJECTION_COLOURS = (
    fixed=:gray,
    growth_only=:steelblue,
    projected=:darkorange,
)

const PROJECTION_LINESTYLES = (
    fixed=:dash,
    growth_only=:dot,
    projected=:solid,
)

const PROJECTION_YLABELS = (
    population="Population",
    proportion_65_plus="Population aged 65+ (%)",
    incidence="Annual TB cases",
    notifications="Annual TB notifications",
    mortality="Annual TB deaths",
    incidence_rate="Incidence per 100,000",
    notification_rate="Notifications per 100,000",
    mortality_rate="Mortality per 100,000",
    latent_prevalence="Latent TB prevalence (%)",
    active_prevalence="Active TB prevalence per 100,000",
)

const PROJECTION_EFFECTS = (
    :population_growth,
    :demographic_composition,
    :combined_demography,
)

const PROJECTION_EFFECT_LABELS = (
    population_growth="Population growth",
    demographic_composition="Composition and turnover",
    combined_demography="Combined demography",
)

const PROJECTION_EFFECT_COLOURS = (
    population_growth=:steelblue,
    demographic_composition=:darkorange,
    combined_demography=:black,
)


"""
    plot_projections!(ax, national, variable; scenarios)

Plot deterministic scenario trajectories on an existing axis.
"""
function plot_projections!(
    ax::Axis,
    national::AbstractDataFrame,
    variable::Symbol;
    scenarios=PROJECTION_SCENARIOS,
)
    scale = variable in (
        :proportion_65_plus,
        :latent_prevalence,
    ) ? 100.0 : 1.0

    ax.xlabel = "Year"
    ax.ylabel = get(
        PROJECTION_YLABELS, variable, string(variable)
    )

    for scenario in scenarios

        df = sort(
            filter(r -> r.scenario == scenario, national),
            :year,
        )

        isempty(df) && continue

        allunique(df.year) ||
            throw(ArgumentError(
                "Multiple draws detected. Summarise ensemble first."
            ))

        lines!(
            ax,
            df.year,
            scale .* df[!, variable];
            color=PROJECTION_COLOURS[scenario],
            linestyle=PROJECTION_LINESTYLES[scenario],
            label=PROJECTION_LABELS[scenario],
            linewidth=2,
        )
    end

    return ax
end


"""
    plot_projections(national; variables, ncols, scenarios)

Plot national demographic and epidemiological projections.
"""
function plot_projections(
    national::AbstractDataFrame;
    variables=(
        :incidence,
        :incidence_rate,
        :notifications,
        :notification_rate,
        :mortality,
        :mortality_rate,
    ),
    ncols::Int=2,
    scenarios=PROJECTION_SCENARIOS,
)
    nrows = cld(length(variables), ncols)

    fig = Figure(
        size=(550 * ncols, 320 * nrows + 80)
    )

    axes = Axis[]

    for (k, variable) in enumerate(variables)

        ax = Axis(
            fig[cld(k, ncols), mod1(k, ncols)]
        )

        plot_projections!(
            ax,
            national,
            variable;
            scenarios,
        )

        push!(axes, ax)
    end

    linkxaxes!(axes...)

    Legend(
        fig[nrows+1, 1:ncols],
        first(axes);
        orientation=:horizontal,
        framevisible=false,
    )

    return fig
end


"""
    plot_projection_effects!(ax, comparison, variable; measure)

Plot paired demographic contrasts on an existing axis.
"""
function plot_projection_effects!(
    ax::Axis,
    comparison::AbstractDataFrame,
    variable::Symbol;
    measure::Symbol=:percentage_change,
)
    labels = (
        difference="Absolute difference",
        ratio="Ratio",
        percentage_change="Percentage change (%)",
    )

    haskey(labels, measure) ||
        throw(ArgumentError("Unsupported comparison measure"))

    ax.xlabel = "Year"
    ax.ylabel = labels[measure]
    ax.title = get(
        PROJECTION_YLABELS, variable, string(variable)
    )

    hlines!(
        ax,
        [measure == :ratio ? 1.0 : 0.0];
        color=:gray,
        linestyle=:dash,
    )

    for effect in PROJECTION_EFFECTS

        df = sort(
            filter(
                r -> r.variable == variable &&
                    r.effect == effect,
                comparison,
            ),
            :year,
        )

        isempty(df) && continue

        allunique(df.year) ||
            throw(ArgumentError(
                "Multiple draws detected. Summarise ensemble first."
            ))

        values = Float64.(coalesce.(df[!, measure], NaN))

        lines!(
            ax,
            df.year,
            values;
            color=PROJECTION_EFFECT_COLOURS[effect],
            label=PROJECTION_EFFECT_LABELS[effect],
            linewidth=2,
        )
    end

    return ax
end


"""
    plot_projection_effects(comparison; variables, measure, ncols)

Plot the decomposition of demographic effects.
"""
function plot_projection_effects(
    comparison::AbstractDataFrame;
    variables=(
        :incidence,
        :incidence_rate,
        :mortality,
        :mortality_rate,
    ),
    measure::Symbol=:percentage_change,
    ncols::Int=2,
)
    nrows = cld(length(variables), ncols)

    fig = Figure(
        size=(550 * ncols, 320 * nrows + 80)
    )

    axes = Axis[]

    for (k, variable) in enumerate(variables)

        ax = Axis(
            fig[cld(k, ncols), mod1(k, ncols)]
        )

        plot_projection_effects!(
            ax,
            comparison,
            variable;
            measure,
        )

        push!(axes, ax)
    end

    linkxaxes!(axes...)

    Legend(
        fig[nrows+1, 1:ncols],
        first(axes);
        orientation=:horizontal,
        framevisible=false,
    )

    return fig
end
using CairoMakie
using Distributions

"""
    plot_prior_posterior(prior, posterior=nothing; kwargs...)

Plot analytical prior densities and optionally overlay
posterior marginal density estimates.

Posterior samples should be supplied as a table with
columns corresponding to parameter names.
"""
function plot_prior_posterior(
    prior::NamedTuple,
    posterior=nothing;
    parameters=collect(keys(prior)),
    labels=Dict(),
    log_parameters=Symbol[],
    ncols=3,
    tail_probability=0.001,
)
    names = collect(parameters)
    nrows = cld(length(names), ncols)

    fig = Figure(
        size=(350 * ncols, 260 * nrows + 50)
    )

    for (i, name) in enumerate(names)

        dist = getproperty(prior, name)

        lo = quantile(dist, tail_probability)
        hi = quantile(dist, 1 - tail_probability)

        use_log = name in log_parameters

        ax = Axis(
            fig[cld(i, ncols), mod1(i, ncols)];
            xlabel=get(labels, name, string(name)),
            ylabel="Density",
        )

        if use_log
            x = range(log10(lo), log10(hi); length=500)
            y = pdf.(dist, 10 .^ x) .*
                log(10) .* 10 .^ x

            ax.xlabel = "log10(" *
                get(labels, name, string(name)) * ")"
        else
            x = range(lo, hi; length=500)
            y = pdf.(dist, x)
        end

        band!(ax, x, zeros(length(x)), y;
            color=(:grey, 0.2))

        lines!(ax, x, y;
            color=:grey40,
            linewidth=2,
            label="Prior")

        if !isnothing(posterior)
            samples = Float64.(
                collect(skipmissing(
                    getproperty(posterior, name)
                ))
            )

            values = display_values(
                samples, name, log_parameters
            )

            if length(unique(values)) >= 2
                density!(ax, values;
                    color=(:steelblue, 0.25),
                    strokecolor=:steelblue,
                    strokewidth=2,
                    label="Posterior")
            elseif !isempty(values)
                vlines!(ax, [first(values)];
                    color=:steelblue,
                    linewidth=2,
                    label="Fixed value")
            end
        end

        if i == 1
            axislegend(ax; position=:rt)
        end
    end

    return fig
end


function plot_prior_posterior(
    problem::CalibrationProblem,
    posterior=nothing;
    kwargs...
)
    return plot_prior_posterior(
        problem.prior, posterior; kwargs...
    )
end
using CairoMakie

"""
    plot_contact_matrix(contact; kwargs...)

Plot an age-specific contact matrix.
Rows represent recipient ages and columns
represent source ages.
"""
function plot_contact_matrix(
    contact::AbstractMatrix;
    title="Age-specific mixing",
    colorlabel="Contacts",
    colorrange=nothing,
    colormap=:viridis,
)
    validate_contact_matrix(contact)

    ages = collect(0:(size(contact, 1)-1))

    fig = Figure(size=(600, 520))

    ax = Axis(
        fig[1, 1];
        title,
        xlabel="Contact age",
        ylabel="Participant age",
        aspect=DataAspect(),
    )

    limits = isnothing(colorrange) ?
             (0.0, maximum(contact)) : colorrange

    hm = heatmap!(
        ax, ages, ages, permutedims(contact);
        colormap,
        colorrange=limits,
    )

    Colorbar(fig[1, 2], hm; label=colorlabel)

    return fig
end


"""
    plot_contact_intensity(contact; kwargs...)

Plot total contact intensity by participant age,
optionally accounting for source infectiousness.
"""
function plot_contact_intensity(
    contact::AbstractMatrix;
    infectiousness=nothing,
    ylabel="Contact intensity",
)
    validate_contact_matrix(contact)

    ages = collect(0:(size(contact, 1)-1))

    fig = Figure(size=(750, 400))

    ax = Axis(
        fig[1, 1];
        xlabel="Age",
        ylabel,
    )

    lines!(
        ax, ages, vec(sum(contact; dims=2));
        linewidth=2.5,
        label="All contacts",
    )

    if !isnothing(infectiousness)
        lines!(
            ax, ages, contact * infectiousness;
            linewidth=2.5,
            label="Potentially infectious contacts",
        )

        axislegend(ax; position=:rt)
    end

    return fig
end
using CairoMakie
using DataFrames
using Statistics

"""
    predictive_intervals(draws, metric; group=:year)

Calculate pointwise median, 50% and 95% predictive
intervals from simulation draws.
"""
function predictive_intervals(
    draws::AbstractDataFrame,
    metric::Symbol;
    group::Symbol=:year,
)
    rows = NamedTuple[]

    for g in groupby(draws, group; sort=true)
        values = filter(
            isfinite,
            Float64.(collect(skipmissing(g[!, metric])))
        )

        isempty(values) && continue

        q = quantile(
            values, [0.025, 0.25, 0.5, 0.75, 0.975]
        )

        push!(rows, (
            group=g[1, group],
            n=length(values),
            q025=q[1],
            q25=q[2],
            median=q[3],
            q75=q[4],
            q975=q[5],
        ))
    end

    return DataFrame(rows)
end


"""
    plot_predictive!(ax, summary; kwargs...)

Draw predictive intervals on an existing Makie axis.
"""
function plot_predictive!(
    ax,
    summary::AbstractDataFrame;
    color=:steelblue,
    label="Predictive median",
    scale=1.0,
)
    x = summary.group

    band!(
        ax, x,
        scale .* summary.q025,
        scale .* summary.q975;
        color=(color, 0.15),
        label="95% interval",
    )

    band!(
        ax, x,
        scale .* summary.q25,
        scale .* summary.q75;
        color=(color, 0.30),
        label="50% interval",
    )

    lines!(
        ax, x,
        scale .* summary.median;
        color,
        linewidth=2,
        label,
    )

    return ax
end


"""
    plot_predictive_summary(draws, metrics; kwargs...)

Generate a multi-panel predictive summary figure.

Optional observations are supplied as a dictionary
mapping metrics to tables with year and value columns.
"""
function plot_predictive_summary(
    draws::AbstractDataFrame,
    metrics;
    labels=Dict(),
    scales=Dict(),
    observations=Dict(),
    ncols=2,
    color=:steelblue,
    prediction_label="Predictive median",
    log_metrics=Symbol[],
    year_step=2,
)
    nrows = cld(length(metrics), ncols)

    fig = Figure(
        size=(550 * ncols, 320 * nrows)
    )

    for (i, metric) in enumerate(metrics)

        summary = predictive_intervals(draws, metric)
        scale = get(scales, metric, 1.0)

        use_log = metric in log_metrics &&
            all(>(0), summary.q025)

        if use_log && haskey(observations, metric)
            obs = observations[metric]

            use_log = all(>(0), obs.value)

            if :lower in propertynames(obs)
                use_log = use_log && all(>(0), obs.lower)
            end
        end

        if metric in log_metrics && !use_log
            @warn "Using linear scale for $metric due to non-positive values"
        end

        ax = Axis(
            fig[cld(i, ncols), mod1(i, ncols)];
            title=get(labels, metric, string(metric)),
            xlabel="Year",
            yscale=use_log ? log10 : identity,
            xticks=minimum(draws.year):year_step:maximum(draws.year),
        )

        plot_predictive!(
            ax, summary;
            color,
            label=prediction_label,
            scale,
        )

        if haskey(observations, metric)
            obs = observations[metric]

            is_who = :source in propertynames(obs) &&
                all(==("WHO estimate"), obs.source)

            obs_color = is_who ? :darkorange : :black
            obs_label = is_who ? "WHO estimate" : "Observed"
            obs_marker = is_who ? :diamond : :circle

            if all(
                c -> c in propertynames(obs),
                (:lower, :upper)
            )
                rangebars!(
                    ax,
                    obs.year,
                    scale .* obs.lower,
                    scale .* obs.upper;
                    color=obs_color,
                    whiskerwidth=6,
                    linewidth=1.5,
                )
            end

            scatter!(
                ax,
                obs.year,
                scale .* obs.value;
                color=obs_color,
                marker=obs_marker,
                markersize=7,
                label=obs_label,
            )
        end

        if !use_log
            ylims!(ax, 0, nothing)
        end

        axislegend(
            ax;
            position=:rt,
            labelsize=10,
        )
    end

    return fig
end

"""
    plot_predictive_comparison(first, second, metrics; kwargs...)

Compare two sets of predictive draws using their
median and pointwise 95% intervals.
"""
function plot_predictive_comparison(
    first_draws::AbstractDataFrame,
    second_draws::AbstractDataFrame,
    metrics;
    labels=Dict(),
    scales=Dict(),
    observations=Dict(),
    series_labels=("Prior", "Posterior"),
    colors=(:grey50, :steelblue),
    ncols=2,
)
    nrows = cld(length(metrics), ncols)
    fig = Figure(size=(550*ncols, 320*nrows))

    for (i, metric) in enumerate(metrics)
        ax = Axis(
            fig[cld(i, ncols), mod1(i, ncols)];
            title=get(labels, metric, string(metric)),
            xlabel="Year",
        )

        scale = get(scales, metric, 1.0)

        for (draws, color, label) in zip(
            (first_draws, second_draws),
            colors,
            series_labels,
        )
            s = predictive_intervals(draws, metric)

            band!(
                ax, s.group,
                scale .* s.q025,
                scale .* s.q975;
                color=(color, 0.2),
            )

            lines!(
                ax, s.group,
                scale .* s.median;
                color,
                linewidth=2,
                label,
            )
        end

        if haskey(observations, metric)
            obs = observations[metric]

            is_who = :source in propertynames(obs) &&
                all(==("WHO estimate"), obs.source)

            obs_color = is_who ? :darkorange : :black
            obs_label = is_who ? "WHO estimate" : "Observed"
            obs_marker = is_who ? :diamond : :circle

            if all(
                c -> c in propertynames(obs),
                (:lower, :upper)
            )
                rangebars!(
                    ax,
                    obs.year,
                    scale .* obs.lower,
                    scale .* obs.upper;
                    color=obs_color,
                    whiskerwidth=6,
                    linewidth=1.5,
                )
            end

            scatter!(
                ax,
                obs.year,
                scale .* obs.value;
                color=obs_color,
                marker=obs_marker,
                markersize=7,
                label=obs_label,
            )
        end

        ylims!(ax, 0, nothing)
        axislegend(ax; position=:rt, labelsize=10)
    end

    return fig
end

"""
    plot_predictive_by_age(draws, metrics; kwargs...)

Plot age-specific predictive medians and
50% and 95% intervals.
"""
function plot_predictive_by_age(
    draws::AbstractDataFrame,
    metrics;
    age_labels,
    labels=Dict(),
    observations=Dict(),
    color=:steelblue,
    prediction_label="Predictive median",
)
    fig = Figure(size=(550*length(metrics), 450))

    for (i, metric) in enumerate(metrics)
        ax = Axis(
            fig[1, i];
            title=get(labels, metric, string(metric)),
            xlabel="Age group",
            xticks=(1:length(age_labels), age_labels),
            xticklabelrotation=π/4,
        )

        s = predictive_intervals(
            draws, metric;
            group=:age_group,
        )

        x = [
            findfirst(==(g), age_labels)
            for g in s.group
        ]

        all(v -> !isnothing(v), x) ||
            error("Unrecognised age group")

        x = Int.(x)

        rangebars!(
            ax, x, s.q025, s.q975;
            color,
            linewidth=1.5,
            whiskerwidth=8,
            label="95% interval",
        )

        rangebars!(
            ax, x, s.q25, s.q75;
            color,
            linewidth=5,
            label="50% interval",
        )

        scatter!(
            ax, x, s.median;
            color,
            markersize=9,
            label=prediction_label,
        )

        if haskey(observations, metric)
            obs = observations[metric]

            ox = Int[
                findfirst(==(g), age_labels)
                for g in obs.age_group
            ]

            scatter!(
                ax, ox, obs.value;
                color=:black,
                marker=:diamond,
                markersize=10,
                label="Observed",
            )
        end

        ylims!(ax, 0, nothing)
        axislegend(ax; position=:rt, labelsize=10)
    end

    return fig
end

"""
    plot_predictive_groups(draws; kwargs...)

Plot expected and replicated observations across
multiple groups, with one time-series panel per group.

Draws must contain year, expected, predictive,
observed and the specified group column.
"""
function plot_predictive_groups(
    draws::AbstractDataFrame;
    group=:age_group,
    group_order=unique(draws[!, group]),
    labels=Dict(),
    ncols=3,
    scale=1.0,
    ylabel="",
    year_step=3,
)
    nrows = cld(length(group_order), ncols)

    fig = Figure(
        size=(420*ncols, 300*nrows + 60)
    )

    for (i, name) in enumerate(group_order)

        d = filter(
            r -> r[group] == name,
            draws,
        )

        isempty(d) && continue

        ax = Axis(
            fig[cld(i, ncols), mod1(i, ncols)];
            title=get(labels, name, string(name)),
            xlabel="Year",
            ylabel,
            xticks=minimum(d.year):year_step:maximum(d.year),
        )

        expected = predictive_intervals(d, :expected)
        predictive = predictive_intervals(d, :predictive)

        # Full observation uncertainty
        band!(
            ax,
            predictive.group,
            scale .* predictive.q025,
            scale .* predictive.q975;
            color=(:steelblue, 0.15),
            label="Predictive 95%",
        )

        # Parameter uncertainty
        band!(
            ax,
            expected.group,
            scale .* expected.q025,
            scale .* expected.q975;
            color=(:steelblue, 0.35),
            label="Parameter 95%",
        )

        lines!(
            ax,
            expected.group,
            scale .* expected.median;
            color=:steelblue,
            linewidth=2,
            label="Posterior median",
        )

        obs = unique(
            select(d, :year, :observed)
        )

        dropmissing!(obs)

        scatter!(
            ax,
            obs.year,
            scale .* obs.observed;
            color=:black,
            markersize=7,
            label="Observed",
        )

        ylims!(ax, 0, nothing)

        if i == 1
            Legend(
                fig[nrows+1, 1:ncols],
                ax;
                orientation=:horizontal,
                framevisible=false,
            )
        end
    end

    return fig
end
using CairoMakie
using DataFrames

"""
    plot_population_composition(data, compartments; kwargs...)

Plot the age-specific population composition as
stacked percentages.

The supplied compartment columns must collectively
represent the entire living population.
"""
function plot_population_composition(
    data::AbstractDataFrame,
    compartments;
    labels=Dict(),
    colors=Makie.wong_colors(),
    title="Epidemiological population composition",
)
    d = sort(data, :age)

    total = vec(sum(Matrix(d[:, compartments]); dims=2))

    all(>(0), total) ||
        error("Nonpositive population in an age class")

    fig = Figure(size=(950, 450))

    ax = Axis(
        fig[1, 1];
        title,
        xlabel="Age (years)",
        ylabel="Population (%)",
    )

    lower = zeros(nrow(d))

    for (i, compartment) in enumerate(compartments)

        upper = lower .+
            100 .* d[!, compartment] ./ total

        band!(
            ax, d.age, lower, upper;
            color=colors[mod1(i, length(colors))],
            label=get(
                labels, compartment, string(compartment)
            ),
        )

        lower = upper
    end

    ylims!(ax, 0, 100)
    xlims!(ax, extrema(d.age)...)

    Legend(fig[1, 2], ax; framevisible=false)

    return fig
end


"""
    plot_compartment_prevalence(data, compartments; kwargs...)

Plot age-specific compartment prevalence per
specified population size.
"""
function plot_compartment_prevalence(
    data::AbstractDataFrame,
    compartments;
    labels=Dict(),
    scale=1e5,
    title="Age-specific prevalence",
)
    d = sort(data, :age)

    fig = Figure(size=(850, 450))

    ax = Axis(
        fig[1, 1];
        title,
        xlabel="Age (years)",
        ylabel="Prevalence per $(Int(scale))",
    )

    for compartment in compartments
        lines!(
            ax,
            d.age,
            scale .* d[!, compartment] ./ d.population;
            linewidth=2.5,
            label=get(
                labels, compartment, string(compartment)
            ),
        )
    end

    ylims!(ax, 0, nothing)
    axislegend(ax; position=:lt)

    return fig
end