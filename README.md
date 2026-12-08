# TB Kiribati Julia

A research codebase for age-structured tuberculosis analysis in Kiribati,
centred on the DoddExtended epidemiological model. The package combines
cohort-based historical initialisation, WHO surveillance observations, WPP
2024 demography and Prem contact patterns.

## Scientific workflow

Maintained analyses use one epidemiological model and the canonical processed
datasets under `data/processed/`. Immutable source datasets and processing
metadata are under `data/raw/`.

```julia
using TBKiribatiJulia
include("scripts/common/kiribati_setup.jl")

inputs = setup_kiribati_data(
    start_year=1970,
    end_year=2026,
    output_years=2013:2025,
)
model = DoddExtendedTBModel(
    inputs.contact,
    inputs.presentation.presentation;
    reinfection=true,
)
```

The package loader `ProcessedData` reads named processed tables and constructs
the demographic inputs. The standard demographic projection analysis compares
three demographic assumptions from a shared epidemiological starting state:

- `EquilibriumDemography`: fixed reference age-specific population and
  reference-year background mortality for the demographic counterfactual.
- `GrowthOnlyDemography`: evolving total population with the reference age
  distribution held fixed.
- `ProjectedDemography`: age-specific WPP population projections.

The DoddExtended initializer uses the cohort transition-generator method. It
propagates cohorts through age-specific transitions and preserves parameter
differentiability. It does not use epidemiological burn-in. Equilibrium
population scenarios remain available for projections and are distinct from
burn-in simulation.

## Calibration and inference

Calibration and analysis are available through a small set of REPL entry
points. Each entry point takes explicit keywords for costly or scientifically
meaningful choices and writes to its established results directory unless an
output directory is supplied.

```julia
include("scripts/calibrate.jl")
map_fit = calibrate(:map)
chains = calibrate(:mcmc; chains=4, warmup=1500, samples=2500)

include("scripts/predictive.jl")
prior = predictive(:prior; draws=500, seed=20261125)
posterior = predictive(:posterior; draws=500, seed=20261125)

include("scripts/diagnostics.jl")
report = diagnostics(nsim=3000, seed=2026)

include("scripts/projections.jl")
projected = projections(:posterior; ndraws=100, seed=20261125)

include("scripts/figures.jl")
figures(:predictive)
```

Prior predictions vary the six calibrated parameters and simulate annual
random effects and NB2 observation counts. Posterior epidemiology varies
saved MCMC parameters but reports latent expected notifications; it does not
simulate observed counts. Data construction and validation utilities remain
under `scripts/data/` as specialist tools. The separately executable
real-data calibration integration test is
`test/inference/dodd_extended_calibration.jl`.

The established likelihoods, priors and treatment-death cohort choices are
recorded in `docs/consolidation-phase-0.md` and the phase reports.

## Data validation and numerical regression

```powershell
julia --project scripts/data/validate_data.jl
julia --project scripts/data/validate_demography.jl
julia --project scripts/regression_baseline.jl
julia --project test/runtests.jl
```

The deterministic regression values are committed in
`test/reference/doddextended_baseline.csv`; do not regenerate them as part of
ordinary refactoring. Data provenance and units are documented under
`docs/data/`.

## Development

The repository is undergoing a staged consolidation on
`refactor/consolidation`. Phase reports document removals, retained scientific
functionality and verification results. Do not merge this branch into `main`
until the consolidation has been reviewed.
