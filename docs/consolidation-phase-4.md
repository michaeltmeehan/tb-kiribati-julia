# TB Kiribati consolidation — Phase 4: Source architecture simplification

Date: 8 December 2026

Branch: `refactor/consolidation`
Starting commit: `79c3511`

## Result

The package remains focused on DoddExtended. The active package source now has
20 Julia files, down from 55. Source responsibilities and include order are
visible in `src/TBKiribatiJulia.jl`: canonical inputs, numerical state and
demography, model definition and equations, simulation, outputs and
projections, inference and plotting. The equations remain in `dynamics.jl`,
separate from inference and plots. The three builder/processing entry points
used outside the package remain standalone source files.

No epidemiological equations, priors, observation distributions, demographic
callback behavior or solver settings were changed. The consolidated source
files contain the prior implementations in their original order, except for
the removals listed below.

## Inventory and size

Counts use `.jl` files and physical source lines, including all files below
`src/`, `scripts/` and `test/`. Scripts and tests were not restructured in this
phase.

| Area | Before | After |
| --- | ---: | ---: |
| Source files | 55 | 20 |
| Source lines | 10,100 | 8,968 |
| Analysis script files | 67 | 67 |
| Analysis script lines | 16,305 | 16,304 |
| Test files | 20 | 20 |
| Test lines | 4,021 | 4,021 |

The net source reduction is 35 files and 1,132 lines. Of the 20 remaining
source files, 16 are the package entry point and core data/model/simulation/
inference/plotting files; four are standalone WHO, WPP and contact-processing
entry points retained for the data build workflow.

## Final source structure

```text
src/
  TBKiribatiJulia.jl
  data.jl
  demography.jl
  numerics.jl
  model.jl
  parameters.jl
  dynamics.jl
  initialisation.jl
  simulation.jl
  outputs.jl
  projections.jl
  observations.jl
  calibration.jl
  sampling.jl
  predictive.jl
  plotting.jl
  data/
    prem_processing.jl
    who2026.jl
    wpp2024_processing.jl
  mixing/
    prem_reciprocity.jl
```

`demography.jl` holds demographic data and the three maintained population
scenarios. `numerics.jl` holds the living-state/counter layout, simulation
context and contact mixing. `outputs.jl` centralises annual counters,
extraction, aggregation, DoddExtended output definitions and ensemble summaries.
`observations.jl` groups NB2/quadrature primitives and the notification,
recurrence, site and treatment-death likelihoods. `calibration.jl` holds the
problem, density calculations, MAP/MLE optimisation and diagnostics/reporting.

## Removed functionality and abstractions

- Removed package profile-likelihood and annual random-effect post-hoc effect
  summaries, with their plotting functions. Repository-wide checks found no
  maintained script or test consumers. This removes
  `profile_likelihood(s)`, `quadrature_convergence`,
  `posterior_annual_effects`, `plot_profile_likelihood` and
  `plot_annual_effects`. Annual random effects and quadrature remain part of
  the notification likelihood.
- Removed the package sensitivity data/PRCC helpers and their plotting tools.
  No maintained script or test calls `sensitivity_data`,
  `sensitivity_correlations`, `sensitivity_prcc`, `plot_parameter_pairs`,
  `plot_parameter_outcomes` or `plot_prcc_heatmap`; analysis scripts that
  perform their own sensitivity calculations remain unchanged.
- Removed the unused `load_kiribati_presentation` reread wrapper. Maintained
  workflows already pass the loaded presentation rows to
  `kiribati_presentation`. Kept `extended_presentation` for its internal use.
- Removed the generic fallback for
  `calibration_diagnostic_variables`; the DoddExtended diagnostic variable
  list remains explicit.
- Removed exports for low-level CSV readers (`load_annual_counts`,
  `load_site_notifications`, `load_treatment_outcomes`,
  `load_historical_notification_types`), `load_notification_observations`,
  `validate_contact_matrix`, `observation_variance`,
  `observation_year_loglikelihood` and unused analysis/diagnostic helpers. The
  canonical `load_kiribati_surveillance` interface and the scientific
  constructors, likelihoods, projections and maintained plots remain exported.
  Kept `age_and_survive!`, `reconcile_population!` and `annual_windows`
  exported because tests and direct downstream inspection use them.
- Merged the age notification row parser into `data.jl` rather than deleting
  it: `load_kiribati_surveillance` calls it to build canonical observations.
  This consumer was detected by the first suite run and restored before the
  successful run.

The initial suite attempt exposed the parser dependency and one temporary
include-order error (`StateLayout` was needed by demography). Both were fixed;
they were consolidation defects, not pre-existing scientific failures.

## Retained numerical infrastructure

- `StateLayout` still makes the boundary between living compartments and
  cumulative event counters explicit.
- `PreparedSimulation` caches the ODE problem/callback setup reused across
  calibration evaluations. Its dual-number parameter path remains covered by
  ForwardDiff checks.
- Ensemble simulation and summaries remain the maintained posterior
  uncertainty propagation route.
- `AbstractDemography` and the equilibrium, growth-only and projected scenarios
  remain because each is used in the paired demographic comparison.
- `OutputExtraction` builds annual windows once when several requested outputs
  are extracted. `model_outputs` shares that extraction for age-level values;
  age aggregation is centralized in `aggregate_age_groups`.
- MAP and MLE result types remain shared by fitting, diagnostics and reporting.
- `calibration_loglikelihood` calls the same notification, treatment-death,
  recurrence and site likelihood functions used for component reporting. It
  does not maintain a second implementation of those calculations.

The remaining `Val` dispatch for DoddExtended output definitions is localized
to `outputs.jl`. It maps each named scientific output to its event counters or
state compartments; replacing it with string/symbol branching would not reduce
the scientific logic. No generic epidemiological model base class remains.

## Technical appendix assessment

The appendix remains marked as historical and was not rewritten. Its scope and
code-basis statement, ten-state population description, epidemiological
equilibrium burn-in, old likelihood/calibration parameterisation, Bayesian
burn-in/MCMC description, and old code-to-method crosswalk do not describe the
current implementation. The state, contact, transition, and counter sections
may retain useful scientific background, but should be rechecked line by line
against DoddExtended before being treated as current methods. The demographic
scenario comparison concept remains applicable, while the section's exact
workflow and old calibration descriptions need replacement. Comprehensive
editing is deferred until Phase 6 as requested.

## Verification

| Check | Result |
| --- | --- |
| Registered package suite | 5,755/5,755 passed in 2m06.8s |
| Frozen DoddExtended numerical regression | 732/732 passed; references unchanged |
| Real-data DoddExtended calibration integration (`Tsit5`) | 29/29 passed |
| Three demographic scenarios and paired contrasts | Passed for fixed, growth-only and projected scenarios with paired contrasts (`Tsit5`) |
| ForwardDiff | Passed in registered suite and integration test |
| Package load/precompile | Passed |
| `git diff --check` | Passed before final documentation edit |

Julia continues to emit the existing DifferentialEquations deprecation warning
for `u_modified!` in the annual demographic callback. Its callback behavior was
not altered in this phase.

## Remaining complexity and Phase 5

The largest remaining maintenance burden is the distributed analysis
configuration: calibration, prior-predictive, posterior-predictive, diagnostic
and projection scripts still repeat setup and parameter choices. Phase 5 should
make one authoritative calibration configuration and reduce this duplication
without changing scientific defaults. The output-specific `Val` dispatch,
fit result hierarchy, prepared solve and ensemble path remain candidates for
later simplification only if a demonstrated maintained use can be preserved.

## Commits

Commits are listed in the completion message.
