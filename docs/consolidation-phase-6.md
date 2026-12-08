# TB Kiribati consolidation — Phase 6: Analysis workflows

Date: 8 December 2026
Branch: `refactor/consolidation`
Starting commit: `917dae46151fe58be4dac7b30a8381b51edd2290`

## Result

Phase 6 reduces the analysis surface to six REPL entry points while keeping
the shared calibration configuration and specialist data-build/validation
utilities. Completed exploratory analyses were removed from the working tree;
their source remains available in Git history. No epidemiological or
statistical assumptions were changed and no production calibration was run.

```julia
include("scripts/calibrate.jl")
map_fit = calibrate(:map)
mle_fit = calibrate(:mle)
chains = calibrate(:mcmc; chains=4, warmup=1500, samples=2500)

include("scripts/predictive.jl")
prior = predictive(:prior; draws=500, seed=20261125)
posterior = predictive(:posterior; draws=500, seed=20261125)

include("scripts/diagnostics.jl")
report = diagnostics(nsim=3000, seed=2026)

include("scripts/projections.jl")
deterministic = projections(:deterministic)
map_projection = projections(:map)
mle_projection = projections(:mle)
posterior_projection = projections(:posterior; ndraws=100, seed=20261125)

include("scripts/figures.jl")
figures(:predictive)
figures(:treatment_cfr)
figures(:all)

include("scripts/regression_baseline.jl")
```

Keywords select scientifically meaningful run sizes, random seeds, fit type,
and output directory. Outputs default to established result directories; smoke
runs supplied temporary directories.

## Workflow distinctions and retained analyses

- Prior prediction samples the six calibrated parameters, applies annual
  mean-one lognormal effects, and simulates NB2 observed counts. It retains
  national and age-specific latent quantities and observed notification
  predictions.
- Posterior prediction propagates saved MCMC parameter draws through the
  deterministic epidemiological model and reports latent expected
  notifications. It does not present latent means as observed-count
  posterior-predictive draws.
- Diagnostics combine MAP fit checks (notification residuals and temporal
  structure, age fit, recurrence/site/presentation, WHO/detection and
  treatment mortality) with MCMC convergence summaries and prior/posterior
  parameter quantiles.
- Projection workflows share the three demographic scenarios and paired
  annual/cumulative absolute and relative contrasts. Contrasts are computed
  within each parameter draw before interval summaries; national and age-band
  outputs are retained. MAP/MLE use validated calibration artifacts and
  posterior mode validates draw provenance.
- Treatment-CFR sensitivity remains a maintained scientific sensitivity
  analysis, now routed through the `figures` entry point.

## Script inventory decisions

The six maintained public entry points are `calibrate.jl`, `predictive.jl`,
`diagnostics.jl`, `projections.jl`, `figures.jl`, and
`regression_baseline.jl`. Implementation functions remain in the existing
workflow files rather than a new framework. Calibration configuration,
canonical input setup, paths and observation constructors remain in
`scripts/common/`.

Retained specialist scripts are the data builders and validators under
`scripts/data/`, and demography component/migration/projection validators.
They are independent reproducibility and input-validation tools, not model
workflow variants. The DoddExtended calibration and predictive/projection
implementation files, diagnosis implementation, projection figure helpers,
treatment-CFR sensitivity implementation and predictive figure renderers are
retained because the entry points use them. They are not separate supported
analysis interfaces.

Removed 38 completed, superseded, or unused analysis files:

- Calibration audit/benchmark and alternate parameter-count, initialization,
  recurrence and component-comparison scripts.
- MAP/history stability, detection/recurrence/presentation/competing-risk,
  mortality/parameter-release and profile/relapse experiments.
- One-off recovery and SP-detection increase scripts.
- Data exploration/decomposition scripts and top-level exploratory,
  notification-trend, crude projection and demographic-comparison scripts.

These analyses answer bounded historical questions and are preserved in Git
history. Treatment-CFR sensitivity and recurring model-fit diagnostics were
retained because they address recurring interpretation and validation needs.
The Phase 0–5 reports preserve prior findings and scientific choices; Phase 6
does not create a second archive tree.

## Duplication removed and projection startup fix

Root wrappers provide a consistent REPL surface and forward explicit keywords
to the existing implementation. Predictive/figure scripts now accept output
directories instead of relying on implicit working-directory state. The
treatment-CFR plot was moved to the already-declared CairoMakie dependency,
removing a dormant Plots import. Projection setup now separates simulation
years from surveillance observation years: deterministic future simulation
uses 2025–2050 while loading surveillance only through 2024. It no longer
requests nonexistent 2026 notifications or fabricates observations, and the
calibration observation window is unchanged.

The canonical runtime inputs remain under `data/processed/`; raw source tables
and processing metadata remain under `data/raw/` and `data/metadata/`. The
manifest was rebuilt after retiring exploration scripts. Data builders are
the provenance path from raw input to processed files. Legacy result
directories remain in place for Phase 7 review.

One pre-existing output inconsistency remains documented rather than
silently overwritten: tracked calibrated projection tables use a different
epidemiological starting-state construction from the current maintained
calibrated projection, which simulates historical dynamics through 2025.
The current smoke projection reports 2050 fixed, growth-only and projected
incidence of 1012.47, 1351.23 and 1446.00 respectively, while older tracked
tables represent the prior construction. Reconcile this result family and
choose retention/update policy in Phase 7; no scientific assumption was
changed in Phase 6.

## MCMC warning investigation

The Phase 5 NaN initialization warning was traced to DynamicPPL's one-time
`check_model` input-provenance check, which dualizes model arguments, including
ODE problem data. Tsit5 can report initialization NaNs during that debug pass;
this was not evidence of sampler covariance corruption or a changed target.
The sampler now skips this debug-only check (`check_model=false`). Lightweight
sampling then completed without solver NaN warnings. Expected low-ESS warnings
remain for the deliberately tiny smoke chain. A known invalid epidemiological
proposal or unsuccessful ODE solve maps to `-Inf` so Metropolis rejects it;
unexpected exceptions still surface. A deliberately invalid-boundary probe
confirmed `-Inf` handling. No production-length sampling or target change was
made.

## Tests and numerical verification

The complete registered package suite passed 5,761/5,761 in 2m09.5s. Existing
`u_modified!` deprecation warnings from the demographic callback remain.
Separate focused checks passed:

| Check | Result |
| --- | ---: |
| Frozen DoddExtended regression | 732 values passed; reference not regenerated |
| Real-data calibration integration | 29/29 |
| Growth-only / three-scenario demography verification | 18/18 |
| Prior predictive smoke | 1 seeded draw; 12 annual and 8 age-band rows |
| Posterior epidemiology smoke | 4 draws across 4 chains; 2023–2024 output |
| Diagnostics smoke | MAP diagnostics and MCMC summaries completed |
| MAP calibration smoke | Completed at one-iteration cap; expected nonconvergence |
| MLE calibration smoke | Completed at one-iteration cap; expected nonconvergence |
| MCMC smoke | 2 chains, 1 warmup + 2 retained draws each; completed |
| Deterministic projections | 2025–2050 run; 195/195 and decomposition 15/15 |
| Calibrated MAP projections | Full 2025–2050 run completed |
| Calibrated posterior projections | MAP + 2 posterior draws across all scenarios completed |
| Predictive figures | Completed |
| Treatment-CFR sensitivity figures | Completed with CairoMakie |
| Legacy MCMC provenance compatibility | Passed using temporary draw table and preserved metadata |

Smoke calibration results are not replacement fits. Existing projection
results were not overwritten; all workflow smokes used temporary output
directories. Predictive outputs have deterministic seeds. The frozen 732-value
reference is unchanged.

## Test inventory reconciliation and size

The Phase 5 report's apparent decrease from 4,021 to 3,193 test lines was a
PowerShell aggregation error. Counting physical lines per file gives 4,021 at
the Phase 4 commit and 4,032 at the Phase 5 commit; the test tree did not lose
coverage, and the latter adds eleven assertion lines. Phase 6 leaves all 20
test files and 4,032 lines unchanged.

| Area | Phase 4 | Phase 5 start | Phase 6 working tree |
| --- | ---: | ---: | ---: |
| `src/` Julia files / lines | 20 / 8,968 | 20 / 8,977 | 20 / 8,977 |
| `scripts/` Julia files / lines | 67 / 16,304 | 66 / 15,980 | 36 / 6,658 |
| `test/` Julia files / lines | 20 / 4,021 | 20 / 4,032 | 20 / 4,032 |

Script counts include shared configuration, projection/figure implementation,
data build and validation utilities. Thus the six public workflow entry
points coexist with necessary specialized implementation and data tools.

## Risks, human review and next steps

Review the 2050 projection-start-state discrepancy before adopting or
regenerating the historical result family. Decide in Phase 7 which generated
result directories are scientific deliverables and which are reproducible
scratch outputs. The repository has calibration provenance but no committed
`posterior_draws.csv` at present; posterior workflows require a compatible
locally generated draw file. The short MCMC smoke verifies execution and
invalid-proposal handling, not chain convergence or posterior adequacy.

Recommended next sequence: review this report and the output discrepancy;
then in Phase 7 inventory generated results and reproducibility, decide
retention policy, and only then remove or regenerate selected artifacts.
Do not merge to `main` until the consolidation is reviewed.
