# TB Kiribati consolidation — Phase 8

Date: 8 December 2026  
Branch: `refactor/consolidation`  
Phase 8 base: `db7c5e4`

## Result

The consolidated repository maintains one DoddExtended package and six
user-facing Julia script entry points: calibration, predictive analysis,
diagnostics, projections, figures and legacy numerical regression. Package
implementations live in `src/`; shared Kiribati data and calibration setup is
under `scripts/common/`; data builders and validators remain separate
specialist utilities. Canonical source and processed datasets, validation
records, the technical appendix, fit provenance and compact numerical
references remain tracked. Generated fits, posterior draws, logs, figures and
projection outputs are ignored. The repository remains on
`refactor/consolidation`; it was not merged into `main`.

There are 35 Julia scripts, including the new authoritative projection
regression runner. The six public analysis entry points use implementation
scripts directly; remaining scripts have an independent data
build/validation or scientific implementation role. No extra infrastructure
was introduced for hypothetical future workflows.

## Projection regression

Added `scripts/DoddExtended/projection_regression.jl` and
`test/reference/authoritative_projection.csv`, containing 50,782 full
precision deterministic values. The runner reads the six full-precision MAP
parameters and four likelihood components from
`test/reference/calibration_fit_reference.csv`, verifies the likelihoods
against the authoritative calibration configuration, constructs the cohort
state in 1970, and simulates through the 2024–2025 callback. It independently
checks WPP 2025 population by age and verifies that fixed, growth-only and
projected projections start from the identical post-callback vector.

The fixture covers national annual and cumulative epidemiological outputs,
age bands, single-year age profiles, and the paired absolute and relative
scenario contrasts. The 732-value `doddextended_baseline.csv` remains byte-for-
byte unchanged and is explicitly documented as containing superseded legacy
projection entries. The new regression passes 50,782/50,782 values. The
historical and projection definition follows the implementation: annual
incidence sums fast progression, slow progression and relapse counters;
cumulative quantities sum annual outputs through each reporting year.

## Environment and documentation

Julia 1.13.3 was used to resolve, instantiate and load the environment.
`Manifest.toml` is now tracked. The manifest pins the complete resolved
package graph, including platform-specific Julia artifact versions. The
Windows x86_64 environment instantiated successfully. The installation
procedure, Tsit5 solver, `abstol=1e-8`, `reltol=1e-6`, quadrature order 40,
annual callbacks, Optim and RobustAdaptiveMetropolis workflows are documented
in the README. External WPP/Prem extraction still requires the documented R
toolchain; the processed canonical inputs support the Julia workflows.

Project dependency audit removed unused direct dependencies BenchmarkTools,
DynamicPPL, FlexiChains, GLM, StatsAPI and StatsBase; declared OrdinaryDiffEq
and the SHA standard library directly for maintained calibration and
provenance workflows; retained DelimitedFiles for data utilities; and relaxed
obsolete patch-level constraints while preserving the package versions
selected in the committed manifest. The resulting Project declares 20 direct
dependencies.

The README was replaced with current scientific purpose, package structure,
installation, canonical data and validation, calibration, prior and posterior
prediction, diagnostics, three demographic scenarios, figures, tests,
regression provenance and generated-output retention. Its REPL examples have
the active public keywords. It distinguishes immediately runnable workflows
from those requiring local fits or draws, and says one-iteration fits are
smokes rather than converged calibrations.

The historical technical appendix now describes current states, cohort-based
initialisation, natural-history and observation specification, annual
demographic reconciliation, likelihood components, calibration priors,
projection scenarios and contrast definitions. It records unresolved
scientific interpretations for author review: cohort initialisation,
observation dependence, mortality conventions, dynamic population
reconciliation and scenario contrast direction. Historical phase reports and
archived source descriptions remain historical evidence.

## Technical review

SciML 3.56's deprecation warning explicitly identified
`derivative_discontinuity!` as the replacement for `u_modified!`. The annual
callback now calls the documented API. The change passed the complete
registered suite and both numerical regressions without changing reference
values.

MCMC proposal handling was reviewed. The sampler evaluates the likelihood in
the same six free parameter coordinates, returns `-Inf` for recognized invalid
initialisation or ODE proposals, and the linked target adds the free-parameter
prior densities and link Jacobians. The runtime target check matches the
computed conditional posterior in linked coordinates; an invalid cohort
proposal returns `-Inf`. Unrecognized exceptions are rethrown. Existing
automatic-differentiation foundation and likelihood checks passed (85
assertions).

Treatment-CFR sensitivity remains provisional: its calibration warns and
marks scenario C provisional when the MAP optimizer does not converge. No
production recalibration or posterior sampling was run.

## Verification results

All generated outputs below used an isolated temporary directory unless the
check is read-only. The clean Julia environment loaded successfully.

| Check | Result |
| --- | --- |
| Registered suite, `julia --project test/runtests.jl` | Passed, 5,763/5,763 |
| `Pkg.test()` | Passed, 5,763/5,763 |
| Frozen legacy regression | Passed, 732/732; reference unchanged |
| Authoritative projection regression | Passed, 50,782/50,782 |
| Real-data calibration integration | Passed, 29/29 |
| Processed surveillance validation | Passed, 625/625 |
| WPP2024 rebuild versus processed tables | Exact equality in 11 compared outputs |
| Automatic differentiation checks | Passed, 85/85 |
| MAP smoke | Ran; `converged=false` at one-iteration cap |
| MLE smoke | Ran; `converged=false` at one-iteration cap |
| MCMC smoke | Two chains, one warm-up and two saved draws per chain; completed, `not_assessed` |
| Prior predictive smoke | One draw completed successfully |
| Deterministic projections | Passed, 195 assertions; decomposition passed, 15 assertions |
| Predictive figure generation | Completed from one-draw prior smoke output |
| Posterior/sensitivity figures | Require corresponding local posterior or sensitivity outputs |

MAP/MLE/MCMC smokes are execution checks only. Their posterior predictions,
diagnostics and calibrated projection workflows require compatible local fit
metadata or posterior draws, so they are not claimed as clean-checkout
workflow passes. The deterministic projection smoke uses the documented
parameter-median demonstration and is not a calibrated result.

Ordinary tests and analysis smokes did not modify canonical raw or processed
inputs. Analysis runs used temporary result and figure directories. `.gitignore`
continues to ignore `/results/`, `/output/`, `/figs/` and LaTeX compilation
artifacts while allowing the committed `Manifest.toml` and regression fixtures.
After the full run, `git diff --check` passed; generated results and temporary
outputs were not added to the repository.

## Consolidation reductions

The Phase 6 report measured `src/` at 8,977 lines and `scripts/` at 6,685
lines, down from the original measured 8,968 and 16,304 lines respectively.
The test source grew from 4,021 to 4,032 lines while its maintained test-file
count fell from 20 to 20 through removal of obsolete tests; the script tree
fell from 67 to 34 Julia files. These staged counts are reported from their
phase baselines; no artificial file-count target was applied in Phase 8. Since
the Phase 7 base, Phase 8 adds one script and one CSV reference and changes
documentation, direct dependencies, the callback API and registered tests.

Tracked paths have fallen from 588 on `main` to 150 on the Phase 7 base before
Phase 8; Phase 8 adds the pinned manifest, projection script and projection
fixture, for 153 tracked paths after commit. Historical data copies, obsolete
models and exploratory result products were removed in earlier reviewed
phases. Git history remains unchanged.

## Remaining limitations and author decisions

- No production MAP/MLE calibration or sufficiently long posterior sampling
  was performed; scientific convergence and uncertainty are not established.
- The treatment-CFR sensitivity scenario has previously reached its
  iteration cap without convergence and remains provisional.
- Projection uncertainty omits demographic uncertainty and conditions on
  fitted parameter values or retained parameter draws.
- Authors should confirm the interpretation of cohort initialisation, the
  addition of overlapping observation likelihood components, calibrated
  mortality assumptions, annual WPP population reconciliation, and contrast
  directions before publication.
- The `u_modified!` deprecation is resolved using the named SciML API
  replacement. The pinned environment was verified on Windows x86_64; another
  platform should use Julia 1.13.3 so Pkg can select its platform artifacts.
- Output writers create their own directories. The repository's ordinary
  outputs remain ignored under the retention policy.

## Commits and merge readiness

The Phase 8 source and documentation are recorded in commit `TO_BE_FILLED`.
The Phase 8 projection regression and committed manifest are recorded in
commit `TO_BE_FILLED`.

**Merge readiness:** the code, pinned environment, regression coverage, data
validation and maintained execution smokes are verified on
`refactor/consolidation`. The branch is ready for independent technical and
scientific author review. A merge decision should wait for that review and the
outstanding scientific decisions above; Phase 8 does not merge into `main`.
