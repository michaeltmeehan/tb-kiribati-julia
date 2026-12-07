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