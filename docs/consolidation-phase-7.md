# TB Kiribati consolidation — Phase 7: Result management

Date: 8 December 2026
Branch: `refactor/consolidation`
Starting commit: `07976fb`

## Projection discrepancy and provenance

The maintained calibrated projection uses the six-parameter MAP recorded in
`test/reference/calibration_fit_reference.csv`; its fitted parameters and all
five likelihood components match the prior committed
`results/DoddExtended/six_parameter_map` tables to full stored precision. The
joint log likelihood is −864.4918634037593. The shared calibration
configuration has a 1970–2026 calibration simulation, notification outputs
for 2013–2024, national notifications through 2025, recurrence for 1996–2024,
site observations for 1970–2025, and treatment-death cohorts for 2012–2023.
It uses quadrature order 40, Tsit5, `abstol=1e-8`, `reltol=1e-6`, and the
Phase 5 fixed parameters including treatment CFR 0.061060494210667116.

The superseded projection values are in the `map_fitted` rows of the frozen
`test/reference/doddextended_baseline.csv`. That generator constructed the
cohort initial state at 1970 and passed it directly to a projection beginning
in 2025. The projection-start demographic callback reconciled this state to
the 2025 WPP age population, but its TB compartment composition had not
undergone historical simulation or cohort ageing from 1970 through 2025. The
old result therefore has valid population totals (137,468 in the fixed
scenario and 183,463 in the projected scenario at 2050) but a different
epidemiological age/history distribution. The maintained workflow simulates
that complete historical interval with the
calibrated parameters, takes the post-2024→2025 demographic callback state,
and checks its age-specific population against WPP 2025. Every demographic
scenario then starts from a copy of this same state. Fixed, growth-only and
projected demographic scenario definitions are unchanged.

The numerical comparison below holds the MAP parameter vector, fixed
parameters, output definitions, three demographic scenarios, and Tsit5
solver family constant. Historical initialization is the material difference.
Both projection paths use the simulation defaults (`abstol=1e-8`,
`reltol=1e-6`). The maintained projections generate annual, cumulative,
age-profile and paired contrast outputs; the old baseline records annual
outputs and selected age/contrast summaries.

| 2050 incidence | Superseded | Maintained | Difference | Relative |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 626.195 | 1,012.469 | +386.274 | +61.7% |
| Growth only | 835.712 | 1,351.228 | +515.516 | +61.7% |
| Projected | 895.439 | 1,446.002 | +550.563 | +61.5% |

These counts are scenarios conditional on the same fit, not alternative
calibrations. The old result family is retained only in Git history and the
compact frozen regression reference. It must not be cited as the maintained
projection or recreated by changing the model to match it. The regression
generator remains useful as a numerical regression of the legacy initial
state and has not been altered.

## Result retention policy

Generated analyses are disposable and reproducible. Version control retains
the raw source datasets, canonical processed datasets, source and validation
documentation, the technical appendix `.tex` source, and compact numerical
regression/calibration references with provenance. No generated analysis
result is an exception requiring permanent retention. Git history preserves
the former committed results without a new archive directory.

Generated calibration diagnostics, MCMC chains and draws, predictive and
projection tables, figures, intermediate and audit tables, logs, and LaTeX
compilation products are ignored. Standard workflow output remains under
`results/`; figure-only output may use `figs/` or an explicit temporary
directory. Clean checkouts create output directories when writing results.

## Calibration references and provenance

`test/reference/calibration_fit_reference.csv` is the minimal reusable MAP
parameter vector plus notification, recurrence, site, treatment-death and
total likelihoods. Values were copied at full decimal precision from
`results/DoddExtended/six_parameter_map/parameters.csv` and
`likelihood_components.csv`, committed in the historical result family on
2026-12-07 (parameter-table provenance commit
`31461a449e65d4dcf385eff54ac904b099f12fb7`). They are independently
represented by the unchanged `map_fitted` likelihood and parameter rows of
the frozen 732-value regression. This fixture is a reference for
reproducibility, not a replacement calibration output. Complete calibration
result directories are not retained.

The registered package test suite does not read calibration result
directories. The separate frozen numerical regression generator also reads
only canonical input data and its compact 732-value fixture; it does not
require generated outputs. Calibrated projection and diagnostics workflows
do require a locally generated compatible fit. Posterior workflows also
require locally generated compatible draws and their metadata.

## Scripts

There are six user-facing scientific entry points: calibration, predictive,
diagnostics, projections, figures, and frozen regression. Supporting Julia
scripts remain where they implement functionality invoked by those entry
points, or independently rebuild/validate raw data and demography. The script
tree contains 34 `.jl` files and two `.R` source-extraction utilities (36
script files total); the earlier count of 36 Julia files conflated the two R
files with Julia. All 34 Julia files have a called implementation or
independent build/validation role. The calibration configuration, path and
observation helpers are shared; data preparation and validation utilities
remain specialist tools. No supporting script required removal in this
phase. Removed exploratory analyses and their result products remain
discoverable in Git history. There is no file-count target.

## Verification results

Checks performed with no `results/` directory present:

| Check | Result |
| --- | ---: |
| Fresh `Pkg.instantiate()` without a Manifest; package load | Passed |
| Registered package test suite, fresh resolution | 5,761 / 5,761 |
| Frozen numerical regression, fresh resolution | 732 values passed; unchanged |
| Real-data calibration integration | 29 / 29 |
| Processed-data validation | 625 / 625 |
| WPP2024 rebuild against processed tables | Exact equality for population, fertility, mortality and migration outputs |
| Three-scenario demography check | 18 / 18 |

The existing compatibility-resolved environment also passed the registered
suite (5,761/5,761) and frozen regression (732/732). Expected OrdinaryDiffEq
deprecation warnings from the demographic callback remain; callback behavior
was outside scope and unchanged.

Workflow smoke checks used new local outputs and isolated output directories:

- One-iteration MAP and MLE completed with `converged=false` in their metadata.
- MCMC completed with two chains, one warmup step and two retained draws per
  chain. Its metadata says `converged=not_assessed`; ESS/R-hat are undefined
  for this deliberately tiny run.
- Prior prediction completed for one draw; posterior epidemiology completed
  for two draws across the two smoke chains. Selected draw outputs record
  their source convergence state, sample count and warmup count.
- MAP calibrated projections completed in all three demographic scenarios;
  their selected-parameter metadata records `fit_converged=false`.
- Posterior-paired projections completed for two draws in all three
  scenarios; both draws succeeded. Deterministic projections passed 195
  assertions and the decomposition check passed 15.
- MAP diagnostics reported `Converged: false`, as recorded in the input fit.
- Predictive and treatment-CFR figure entry points completed in isolated
  temporary directories. The treatment-CFR sensitivity recalibration reached
  its 1,500-iteration cap without convergence and remains provisional; it did
  not replace a production fit.

The tracked files changed after these commands are only the intentional
Phase 7 source, reference, documentation and generated-output index changes.
The committed processed-data inputs remained untouched. After deleting the
four old root test log files, the full working tree was about 258.0 MB before
and 251.0 MB after; generated results totaling 239,363,226 bytes were kept in
the local workspace. Git-tracked blob size falls from 47,355,284 bytes to
about 10.7 MB. Tracked paths fall from 424 to 150 after adding this report and
the compact calibration fixture.

| Julia source area | Before Phase 7 | After Phase 7 |
| --- | ---: | ---: |
| `src/` | 8,977 lines | 8,977 lines |
| `scripts/` | 6,658 lines | 6,685 lines |
| `test/` | 4,032 lines | 4,032 lines |
| `data/process_tb_calibration_data.jl` | 221 lines | 221 lines |
| Total | 19,888 lines | 19,915 lines |

No Julia script files were removed in Phase 7. The 27 added lines implement
strict calibration/MCMC metadata checks and carry convergence status into
downstream diagnostics and projection outputs.

## Commits

- Workflow and reference validation: `3d0cd9998b31b67863cdcd3fad8912e2ec1c76ee`
- Generated-output removal: `974903af5f841bd8913d03017abd49b86625fbb4`
- Phase 7 audit report: recorded in the commit that adds this section.

## Verification and remaining requirements

Lightweight calibration runs are execution smokes only and do not represent
converged scientific fits. Users still need to run a production calibration
and sufficiently long posterior sampling before interpreting calibrated
uncertainty. `Manifest.toml` remains ignored, so fresh checkouts resolve the
versions allowed by `Project.toml` compatibility bounds; the exact tested
package graph is not pinned in version control. The technical appendix source
has not been rewritten in this phase.

Phase 8 should independently review the projection explanation and numbers,
result ignore policy, test/reference provenance, output compatibility checks,
and a clean-checkout run before considering a merge to `main`.
