"""Resolve explicit canonical processed-data directories."""
function kiribati_data_paths(root::AbstractString)
    data = joinpath(root, "data")
    processed = joinpath(data, "processed")

    return (
        root=root,
        data=data,
        raw=joinpath(data, "raw"),
        wpp2024=joinpath(data, "raw", "wpp2024"),
        prem=joinpath(data, "raw", "prem"),
        who=joinpath(data, "raw", "who", "2026"),
        surveillance=joinpath(processed, "surveillance"),
        estimates=joinpath(processed, "surveillance", "estimates"),
        demography=joinpath(processed, "demography"),
        contacts=joinpath(processed, "contacts"),
    )
end
