using CSV, DataFrames

let
    root = normpath(joinpath(@__DIR__, "..", ".."))
    rawdir = joinpath(root, "data", "raw", "wpp2024")
    processed_dir = joinpath(root, "data", "processed", "demography")

    include(joinpath(root, "src", "data", "wpp2024_processing.jl"))
    read_table(name, directory) = CSV.read(
        joinpath(directory, "$name.csv"), DataFrame)
    rebuilt = WPP2024Processing.process_demography(
        read_table("population", rawdir),
        read_table("fertility", rawdir),
        read_table("mortality", rawdir),
        read_table("migration", rawdir),
        read_table("vital_totals", rawdir),
    )

    specifications = (
        (:population, (:popM, :popF, :pop)),
        (:fertility, (:pasfr, :tfr, :asfr)),
        (:mortality, (:mxM, :mxF, :mxB)),
        (:migration, (:mig, :migration)),
    )

    println("WPP2024 REBUILD VALIDATION AGAINST COMMITTED PROCESSED TABLES")
    for (dataset, columns) in specifications
        current = read_table(string(dataset), processed_dir)
        expected = getproperty(rebuilt, dataset)
        sort!(current, intersect([:year, :age], propertynames(current)))
        sort!(expected, intersect([:year, :age], propertynames(expected)))
        nrow(current) == nrow(expected) || error("$dataset row count differs")

        keys = intersect([:year, :age], propertynames(current))
        all(current[!, key] == expected[!, key] for key in keys) ||
            error("$dataset year/age grid differs")
        for column in columns
            a = Float64.(current[!, column])
            b = Float64.(expected[!, column])
            delta = maximum(abs.(a .- b))
            relative = delta / max(maximum(abs.(b)), eps(Float64))
            println(rpad("$dataset.$column", 28),
                " max_abs=", delta, " max_rel=", relative)
            isapprox(a, b; atol=1e-12, rtol=1e-12) ||
                error("$dataset.$column differs from processed output")
        end
    end
end
