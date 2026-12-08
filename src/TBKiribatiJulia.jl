
module TBKiribatiJulia

using LinearAlgebra
using DifferentialEquations

# The order follows the scientific data flow: inputs, demography, model,
# simulation, outputs, then inference and plotting.
include("data.jl")
include("numerics.jl")
include("demography.jl")
include("model.jl")
include("parameters.jl")
include("dynamics.jl")
include("initialisation.jl")
include("simulation.jl")
include("outputs.jl")
include("projections.jl")
include("sampling.jl")
include("observations.jl")
include("calibration.jl")
include("predictive.jl")
include("plotting.jl")

# ============================================================
# Exports
# ============================================================

# Data
export load_kiribati_surveillance

export combine_notification_observations

# Model interface
export StateLayout, state_layout, nstates, state_index
export state_dimension
export make_parameters, initial_state, priors

# Models
export DoddExtendedTBModel, DoddExtendedTBParameters

export kiribati_presentation
export extended_fixed_parameters

# Demography
export DemographicData,
    get_population,
    fertility_rate,
    mortality_rate,
    migration_flow,
    EquilibriumDemography,
    ProjectedDemography,
    CohortDemography,
    GrowthOnlyDemography,
    apply_demography!,
    target_population

export demographic_mortality_year
export load_age_migration, cohort_migration
export ProcessedData
export age_and_survive!, reconcile_population!, annual_windows

# Mixing
export normalise_model_contacts, adult_infectiousness

# Simulation
export simulate, simulate_from_draw
export PreparedSimulation, prepare_simulation
export simulate_ensemble, summarise_ensemble

# Projections
export project_scenarios, summarise_projections, compare_projections

# Outputs
export annual_events
export aggregate_age_groups
export model_output, model_outputs

# Sampling and inference
export sample_prior

export nb2_loglikelihood, notification_loglikelihood
export NB2Observation

export CalibrationProblem, model_draw, predict,
    notification_fit_rows

export calibration_loglikelihood,
    calibration_logprior,
    calibration_logposterior
export calibration_likelihood_components

export MAPFit, fit_map, calibration_diagnostics

export AnnualRandomEffectNB2Observation
export observation_priors

export AbstractCalibrationFit, MLEFit, fit_mle

export TreatmentDeathObservation,
    treatment_death_probability,
    treatment_death_loglikelihood,
    treatment_death_fit_rows,
    treatment_cfr_posterior

export RecurrentTBObservation,
    recurrence_loglikelihood

export SiteTBObservation, site_loglikelihood

export notification_predictive

# Visualisation and reporting
export plot_calibration_national,
    plot_calibration_by_age,
    save_calibration

export plot_projections,
    plot_projections!,
    plot_projection_effects,
    plot_projection_effects!

export plot_prior_posterior

export plot_contact_matrix,
    plot_contact_intensity

export predictive_intervals,
    plot_predictive!,
    plot_predictive_summary,
    plot_predictive_comparison,
    plot_predictive_by_age,
    plot_predictive_groups

export plot_population_composition,
    plot_compartment_prevalence

end # module TBKiribatiJulia
