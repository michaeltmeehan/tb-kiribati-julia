
using Test
using TBKiribatiJulia

@testset "TBKiribatiJulia model domain" begin

    @testset "Numerical infrastructure and mixing" begin
        include("models/numerical_infrastructure.jl")
        include("models/mixing.jl")
    end

    @testset "Demography" begin
        include("demography/growth_only.jl")
        include("models/demography.jl")
        include("models/cohort_demography.jl")
        include("models/cohort_wpp_integration.jl")
    end

    @testset "Canonical data interface" begin
        include("data/surveillance_paths.jl")
    end

    @testset "Model implementations" begin
        include("models/dodd_extended.jl")
    end

    @testset "Simulation" begin
        include("models/simulation.jl")
        include("models/prepared_simulation.jl")
        include("models/end_to_end.jl")
        include("models/ensemble.jl")
    end

    @testset "Outputs" begin
        include("models/outputs.jl")
        include("models/output_definitions.jl")
    end

    @testset "Inference" begin
        include("scripts/observation_models.jl")
        include("inference/likelihoods.jl")
        include("inference/calibration_foundation.jl")
        include("inference/optimisation.jl")
    end

    @testset "Authoritative calibrated projections" begin
        include("../scripts/DoddExtended/projection_regression.jl")
        result = run_authoritative_projection_regression()
        @test nrow(result) == 50782
        @test result.value[findfirst((result.kind .== "initial") .&
            (result.key .== "maximum_age_population_error"))] < 1e-6
    end
end
