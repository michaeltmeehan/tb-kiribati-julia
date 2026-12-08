# Regenerate predictive and treatment-CFR analysis figures.

function figures(kind::Symbol=:predictive; output_dir=nothing)
    kind in (:predictive, :treatment_cfr, :all) ||
        throw(ArgumentError("kind must be :predictive, :treatment_cfr or :all"))
    previous = get(ENV, "TB_FIGURE_DIR", nothing)
    previous_predictive = get(ENV, "TB_PREDICTIVE_OUTPUT_DIR", nothing)
    isnothing(output_dir) || (ENV["TB_FIGURE_DIR"] = output_dir)
    isnothing(output_dir) || (ENV["TB_PREDICTIVE_OUTPUT_DIR"] = output_dir)
    try
        if kind in (:predictive, :all)
            include(joinpath(@__DIR__, "DoddExtended", "plot_prior_predictive.jl"))
            include(joinpath(@__DIR__, "DoddExtended", "plot_posterior_predictive.jl"))
        end
        if kind in (:treatment_cfr, :all)
            include(joinpath(@__DIR__, "DoddExtended", "plot_treatment_cfr_sensitivity.jl"))
        end
    finally
        if isnothing(previous)
            pop!(ENV, "TB_FIGURE_DIR", nothing)
        else
            ENV["TB_FIGURE_DIR"] = previous
        end
        if isnothing(previous_predictive)
            pop!(ENV, "TB_PREDICTIVE_OUTPUT_DIR", nothing)
        else
            ENV["TB_PREDICTIVE_OUTPUT_DIR"] = previous_predictive
        end
    end
    return output_dir
end

# Examples:
#   include("scripts/figures.jl")
#   figures(:predictive)
#   figures(:treatment_cfr)
