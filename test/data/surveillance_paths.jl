using Test
using TBKiribatiJulia
using DataFrames: DataFrame, nrow
using CSV, LinearAlgebra

include(joinpath(
    @__DIR__, "..", "..",
    "scripts", "common", "kiribati_paths.jl",
))

@testset "Surveillance paths and datasets" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    paths = kiribati_data_paths(root)

    @test isdir(paths.surveillance)
    @test isdir(paths.estimates)
    @test isdir(paths.demography)
    @test isdir(paths.contacts)

    @test isfile(joinpath(paths.contacts, "contact_matrix.csv"))
    @test isfile(joinpath(paths.demography, "population.csv"))

    total = ProcessedData.load_surveillance(:notifications_total; root)
    @test nrow(total) == 45
    age = ProcessedData.load_surveillance(
        :notifications_by_age; years=2023:2025, root)
    @test all(y -> 2023 <= y <= 2025, age.year)
    burden = ProcessedData.load_estimates(:burden_national; years=[2025], root)
    @test nrow(burden) == 1 && only(burden.e_inc_num) == 1100

    demographic_data = ProcessedData.load_demographic_data(; root)
    compatible_data = load_demographic_data(joinpath(root, "data"))
    @test size(demographic_data.population) == (101, 151)
    @test demographic_data.population == compatible_data.population
    @test isapprox(sum(get_population(
        demographic_data, 2023; nages=96)), 133527; atol=1)
    @test demographic_data.first_year == 1950
    @test demographic_data.last_year == 2100

    contact = ProcessedData.load_contacts(; root)
    corrected_contact = ProcessedData.load_contacts(
        variant=:reciprocal_2023; root)
    @test size(contact) == (96, 96)
    @test size(corrected_contact) == (96, 96)
    @test !isapprox(contact, corrected_contact; atol=1e-12)
    @test all(isfinite, contact) && all(contact .>= 0)
    source = Matrix{Float64}(CSV.read(
        joinpath(paths.prem, "solomon_islands_all_16x16.csv"),
        DataFrame; header=false))
    for i in 1:16, j in 1:16
        recipient = first(findall(a -> min(div(a, 5) + 1, 16) == i, 0:95))
        source_ages = findall(a -> min(div(a, 5) + 1, 16) == j, 0:95)
        @test sum(contact[recipient, source_ages]) ≈ source[i, j] atol=1e-12
    end
    @test contact[1, 6] ≈ source[1, 2] / 5
    @test contact[6, 1] ≈ source[2, 1] / 5
    @test !isapprox(source, source')
    normalized_contact = normalise_model_contacts(contact)
    @test isapprox(sum(normalized_contact) / 96, 1.0; atol=1e-14)

    age_labels = [
        "0-4", "5-14", "15-24", "25-34",
        "35-44", "45-54", "55-64", "65+",
    ]

    surveillance = load_kiribati_surveillance(
        paths.surveillance;
        age_labels,
        age_years=2013:2025,
    )

    for field in (
        :age_notifications,
        :national_notifications,
        :recurrent_notifications,
        :site_notifications,
        :treatment_outcomes,
        :treatment_outcomes_all,
        :historical_new_by_type,
    )
        @test !isempty(getproperty(surveillance, field))
    end

    @test !hasproperty(
        surveillance, :historical_new_by_age
    )
    @test nrow(surveillance.age_notification_source) == 103
    @test length(surveillance.historical_new_by_type) == 167

    historical = kiribati_presentation(
        surveillance.historical_new_by_type; years=2007:2012)
    @test size(historical.presentation) == (96, 3)
    @test all(isapprox.(sum(historical.presentation; dims=2), 1.0))
end
