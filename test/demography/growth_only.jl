using Test
using TBKiribatiJulia
using Distributions: median
using SciMLBase: successful_retcode

@testset "Growth-only demography" begin
    data = DemographicData(
        repeat(reshape(collect(1.0:100.0), :, 1), 1, 3) .*
            [1.0 1.1 1.2],
        zeros(40, 3),
        zeros(100, 3),
        zeros(3),
        2025,
        2027,
        10,
        0.485,
    )

    reference_year = 2025

    fixed = EquilibriumDemography(data, reference_year)
    growth = GrowthOnlyDemography(data, reference_year)
    projected = ProjectedDemography(data)

    N0 = get_population(projected, reference_year)

    for year in 2025:2027
        N_fixed = get_population(fixed, year)
        N_growth = get_population(growth, year)
        N_projected = get_population(projected, year)

        @test N_fixed ≈ N0
        @test sum(N_growth) ≈ sum(N_projected)
        @test N_growth ./ sum(N_growth) ≈ N0 ./ sum(N0)
        @test demographic_mortality_year(
            growth, year
        ) == reference_year
    end

    @test target_population(growth, 2025) ≈
        get_population(growth, 2026)

    @testset "Three-scenario projection contrast" begin
        nages = 3
        contact = ones(nages, nages)
        presentation = repeat(
            reshape([0.5, 0.3, 0.2], 1, 3),
            nages, 1,
        )
        model = DoddExtendedTBModel(contact, presentation)
        params = make_parameters(
            model,
            merge(map(median, priors(model)), extended_fixed_parameters()),
        )
        initial = initial_state(
            model,
            params,
            ProjectedDemography(data; nages),
            year=reference_year,
        )

        projections = project_scenarios(
            model,
            params,
            data;
            u0=initial,
            start_year=reference_year,
            end_year=reference_year + 1,
            variables=(:population,),
            abstol=1e-8,
            reltol=1e-6,
        )

        @test keys(projections) ==
            (:fixed, :growth_only, :projected)
        @test all(
            scenario -> successful_retcode(scenario.solution),
            values(projections),
        )
        @test projections.fixed.demography isa EquilibriumDemography
        @test projections.growth_only.demography isa GrowthOnlyDemography
        @test projections.projected.demography isa ProjectedDemography
    end
end
