using TBKiribatiJulia

include(joinpath(@__DIR__, "kiribati_paths.jl"))

"""
    setup_kiribati_data(; start_year=1970, end_year=2025,
        output_years=2013:2024, surveillance_years=output_years, nages=96, ...)

Load the canonical processed Kiribati datasets used by epidemiological
analyses. Returns data objects and observation definitions without constructing
a model or calibration configuration.
"""
function setup_kiribati_data(;
    start_year::Int=1970,
    end_year::Int=2025,
    output_years=2013:2024,
    surveillance_years=output_years,
    nages::Int=96,
)
    root = normpath(joinpath(@__DIR__, "..", ".."))
    paths = kiribati_data_paths(root)
    age_breaks = [0, 5, 15, 25, 35, 45, 55, 65, 96]
    age_labels = [
        "0-4", "5-14", "15-24", "25-34",
        "35-44", "45-54", "55-64", "65+",
    ]
    years = collect(output_years)

    start_year < end_year ||
        throw(ArgumentError("start_year must precede end_year"))
    all(y -> start_year <= y < end_year, years) ||
        throw(ArgumentError("Output years must lie within simulation period"))
    last(age_breaks) == nages ||
        throw(ArgumentError("Age-group definitions require nages=96"))

    demographic_data = TBKiribatiJulia.ProcessedData.load_demographic_data(; root)
    demographic_data.first_year <= start_year ||
        throw(ArgumentError("Demographic data start too late"))
    demographic_data.last_year >= end_year ||
        throw(ArgumentError("Demographic data end too early"))
    contact = TBKiribatiJulia.ProcessedData.load_contacts(; root)

    surveillance = load_kiribati_surveillance(
        paths.surveillance;
        age_labels,
        age_years=surveillance_years,
    )
    age_observations = surveillance.age_notifications
    presentation = kiribati_presentation(
        surveillance.historical_new_by_type;
        years=2007:2012,
        nages,
    )

    return (
        demographic_data=demographic_data,
        demography=ProjectedDemography(demographic_data; nages),
        contact,
        presentation,
        surveillance,
        age_observations,
        age_breaks,
        age_labels,
        start_year,
        end_year,
        output_years=years,
        paths,
        data_dir=paths.data,
        output_dir=joinpath(root, "results", "DoddExtended"),
        surveillance_dir=paths.surveillance,
        demographic_dir=paths.demography,
        contact_file=joinpath(paths.contacts, "contact_matrix.csv"),
    )
end
