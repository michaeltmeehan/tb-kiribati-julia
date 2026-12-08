# TB Kiribati Julia

Research code for age structured tuberculosis transmission, calibration and
demographic projection in Kiribati. The maintained model is DoddExtended with
96 single year age classes and cohort based epidemiological initialisation.
The repository preserves source data, reproducible processed data, code and
compact numerical references. Generated fits, posterior draws and figures
remain local and disposable.

## Install and load

Use the Julia version recorded in `Manifest.toml` (1.13.3). From the repository
root, instantiate the pinned environment and load the package:

```julia
using Pkg
Pkg.instantiate()
using TBKiribatiJulia
```

The environment was resolved and instantiated with Julia 1.13.3 using
`Pkg.resolve(); Pkg.instantiate()`. The manifest records every direct and
transitive Julia package version. The tested platform was Windows x86_64;
Julia's artifact resolver supplies platform-specific binaries. External raw
source extraction still needs the corresponding R packages described under
`docs/data/README.md`.

`Manifest.toml` fixes resolved package versions. With the Julia 1.13 series
installed, a clean checkout needs no generated calibration files to instantiate
and load the package.

## Scientific model

For each age, DoddExtended tracks susceptible, contained, cleared and recovered
infection; incipient infection; three active TB presentations (smear positive,
smear negative and extrapulmonary); and treatment. Continuous transitions are
integrated by an ODE solver. Annual callback updates age cohorts, births,
background mortality, migration and population reconciliation. Infectious
mixing uses the 96 by 96 Prem contact matrix. The initial state is constructed
by propagating a susceptible birth cohort through age specific transition
generators and scaling each surviving age cohort to the demographic population.
This is not an epidemiological burn in.

Calibration fits six parameters: transmission intensity (`beta`, `Lambda0`),
slow progression and relapse (`nu`, `omega`), detection level
(`detection_logitK`), and smear positive relative detection (`r_SP`). The
remaining natural history and observation parameters are fixed by the shared
configuration. The notification likelihood is NB2 with a shared annual
lognormal effect integrated by Gaussian quadrature; recurrence, site and
treatment death likelihoods are additional components. Priors and fixed values
are defined in `scripts/common/kiribati_calibration.jl` and the model source.

## Repository map

- `src/`: package model, simulation, demography, outputs, inference and plots.
- `data/raw/`: source exports and provenance for WHO TB Report 2026, UN WPP
  2024 and Prem et al. contacts.
- `data/processed/`: canonical model inputs used at runtime.
- `scripts/data/`: processing and validation entry points; WPP and Prem source
  extraction also requires R and the documented R packages.
- `scripts/common/`: shared data setup, observation definitions, paths and
  calibration configuration.
- `scripts/DoddExtended/`, `scripts/projections/`: analysis implementations.
- `scripts/{calibrate,predictive,diagnostics,projections,figures}.jl`: REPL
  entry points that include the maintained implementations.
- `test/`: package, real data, differentiation and numerical regression checks.
- `test/reference/`: frozen legacy baseline, MAP provenance and authoritative
  projection regression.
- `docs/data/`: source, definitions, processing and validation documentation.
- `docs/consolidation-phase-*.md`: audit trail. `tex/technical_appendix.tex`
  documents the current methods; its scientific interpretation needs author
  review before publication.

## Data preparation and validation

Processed CSVs are the canonical runtime inputs. Rebuild them from the recorded
raw sources with the scripts in `scripts/data/`; do not edit processed tables
manually. The WHO exports are supplied as retained source files. WPP and Prem
extraction requires the R workflow described in `docs/data/README.md`. In a
Julia REPL, run the maintained validators:

```julia
include("scripts/data/validate_data.jl")
include("scripts/data/validate_demography.jl")
```

Source provenance, units, known inconsistencies and rebuild steps are in
`docs/data/`.

## Calibration and prediction workflows

From the repository root, calibration and predictive entry points are:

```julia
include("scripts/calibrate.jl")
map_fit = calibrate(:map; output_dir="results/DoddExtended/six_parameter_map")

include("scripts/predictive.jl")
prior = predictive(:prior; draws=20, seed=20261208)
posterior = predictive(:posterior; draws=20, seed=20261208)

include("scripts/diagnostics.jl")
report = diagnostics(nsim=100, seed=2026)
```

MAP/MLE calibration starts from repository data and writes fit files locally.
Posterior prediction, MCMC diagnostics and calibrated projections require
compatible locally generated fit or posterior draw files and their metadata;
they do not run immediately from a clean checkout. Prior prediction and
deterministic projections can run without fitted results. MCMC draws are
identified as pilot unless sampling and convergence diagnostics support
scientific inference. A one iteration MAP or MLE smoke fit checks execution
only and is not a converged scientific calibration.

## Demographic projections and figures

The maintained comparison starts each scenario with the same epidemiological
state simulated from cohort initialisation in 1970 through the 2025
demographic callback. It verifies the age specific living population against
WPP 2025. The scenarios are fixed reference demography, growth only with a
fixed age distribution, and projected age specific WPP demography. Annual and
cumulative outputs are compared in paired absolute and relative contrasts.
The fixed scenario is a demographic counterfactual, not an equilibrium TB
burn in.

```julia
include("scripts/projections.jl")
deterministic = projections(:deterministic)
# Requires locally generated MAP files:
calibrated = projections(:map; ndraws=0)

include("scripts/figures.jl")
figures(:predictive)
```

Calibrated projections require compatible MAP output files; posterior
uncertainty additionally requires compatible MCMC draws. Posterior predictive
and treatment-CFR sensitivity figure generation requires their corresponding
locally generated posterior predictive or sensitivity tables and figures.
Predictive figures have been rendered from a one-draw prior smoke output; do
not create synthetic posterior or sensitivity results just to render those
figures.

The shared calibration and projection configuration uses `Tsit5()`,
`abstol=1e-8`, `reltol=1e-6`, order-40 Gaussian quadrature, and annual
demographic callbacks. MAP/MLE use Optim; MCMC uses Turing with
`AdvancedMH.RobustAdaptiveMetropolis`. Run metadata records the method, fixed
and free parameters, optimizer or sampler settings, seed, convergence state,
Julia version and data revision. Figures use CairoMakie.

## Tests and numerical regression

Use the registered suite or the direct project test command, the real data
integration check, and both numerical references:

```julia
using Pkg
Pkg.test()
include("test/inference/dodd_extended_calibration.jl")
include("scripts/regression_baseline.jl")
include("scripts/DoddExtended/projection_regression.jl")
```

The 732 value `doddextended_baseline.csv` is retained unchanged; its projection
entries use the superseded initial state and are a legacy numerical check. The
`authoritative_projection.csv` reference verifies the cohort based historical
trajectory and current three scenario projection. Neither reference may be
silently regenerated. The authoritative fixture can only be initially created
with `TB_PROJECTION_REFERENCE_WRITE=1`; review and preserve provenance for any
intentional update. Calibration fit provenance is in
`calibration_fit_reference.csv`.

## Results and provenance

Standard generated outputs are written under `results/`; figures may also use
`figs/` or an explicit temporary directory. Generated results, posterior
draws, logs and compilation products are ignored by Git. Git retains canonical
raw and processed inputs, source documentation, technical appendix source and
compact regression/calibration references. Recreate generated analyses from
the pinned environment and recorded configuration; do not interpret short
smoke runs as scientific results. Keep this branch on `refactor/consolidation`
for independent review; Phase 8 does not merge it into `main`.
