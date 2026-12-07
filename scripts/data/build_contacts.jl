
using CSV
using DataFrames
using DelimitedFiles
using Statistics

let
    root = normpath(joinpath(@__DIR__, "..", ".."))

    include(joinpath(
        root, "src", "data", "prem_processing.jl"
    ))

    rawdir = joinpath(root, "data", "raw", "prem")
    outdir = joinpath(root, "data", "processed", "contacts")
    mkpath(outdir)

    source = Matrix{Float64}(readdlm(
        joinpath(rawdir, "solomon_islands_all_16x16.csv"),
        ','
    ))

    expanded = PremProcessing.expand_contacts(source)
    recovered = PremProcessing.collapse_contacts(expanded)

    conservation_error = maximum(abs.(recovered .- source))

    @assert conservation_error < 1e-12

    # Compare against the committed canonical processed matrix before writing.
    canonical_path = joinpath(outdir, "contact_matrix.csv")
    isfile(canonical_path) || error("Canonical processed contact matrix is missing")
    current = CSV.read(canonical_path, DataFrame)
    matrix = Matrix{Float64}(current[:, 2:end])
    @assert size(matrix) == size(expanded)

    difference = abs.(matrix .- expanded)

    println("\nCONTACT MATRIX VALIDATION")
    println("Conservation error: ", conservation_error)
    println("Maximum processed difference: ", maximum(difference))
    println("Mean processed difference: ", mean(difference))

    @assert maximum(difference) < 1e-5

    rebuilt = PremProcessing.contact_dataframe(expanded)
    if current.recipient_age != rebuilt.recipient_age ||
        !all(current[!, names(rebuilt)[i]] == rebuilt[!, names(rebuilt)[i]]
            for i in 2:ncol(rebuilt))
        CSV.write(canonical_path, rebuilt; newline="\n")
    end

    metadata = DataFrame(
        key=[
            "source_country",
            "target_country",
            "source_age_groups",
            "target_ages",
            "orientation",
            "adaptation",
            "source_age_allocation",
            "population_weighting",
            "reciprocity_adjustment",
            "normalisation",
        ],
        value=[
            "Solomon Islands",
            "Kiribati",
            "0-4,...,70-74,75+",
            "0-95",
            "recipient_source",
            "source_band",
            "equal_within_band",
            "none",
            "none",
            "none_in_data_processing",
        ],
    )

    metadata_path = joinpath(outdir, "metadata.csv")
    if !isfile(metadata_path) || CSV.read(metadata_path, DataFrame) != metadata
        CSV.write(metadata_path, metadata; newline="\n")
    end

    println("Contact reconstruction successful.")
end
