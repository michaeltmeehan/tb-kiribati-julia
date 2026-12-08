# TB Kiribati consolidation — Phase 5: Unified calibration

Date: 8 December 2026

Branch: `refactor/consolidation`

Starting commit: `b3ada0e6a9cb076cb8223f1167c34e4489f2b920`

## Result

`scripts/common/kiribati_calibration.jl` now defines the shared DoddExtended
calibration problem and configuration. Its explicit NamedTuple settings hold
the historical simulation and observation windows, data selections, age
breaks, priors, six free parameters, fixed medians, treatment-CFR posterior
median, annual observation dispersion, quadrature order, solver and tolerances.
The shared defaults are Tsit5, `abstol=1e-8`, `reltol=1e-6`, sigma/tau prior
scales 0.3, and quadrature order 40.

`include("scripts/DoddExtended/calibrate.jl")` exposes `calibrate(:map)`,
`calibrate(:mle)`, and `calibrate(:mcmc)` in the REPL. For example:

```julia
include("scripts/DoddExtended/calibrate.jl")
map_fit = calibrate(:map)
mle_fit = calibrate(:mle; iterations=1000)
chains = calibrate(:mcmc; chains=4, warmup=1500, samples=2500)
```

MAP and MLE use one output writer and the existing package fitting routines.
MCMC uses the same `CalibrationProblem`, likelihood and priors. The
RobustAdaptiveMetropolis sampler, prior-support link transformations and
pilot covariance are preserved. Method-specific starting values and sampling
controls are explicit in the shared config/workflow.

## Findings and preserved differences

All three maintained inference scripts used the same six free parameters and
scientific observation/problem specification. Their starts and optimizer vs
sampler controls differed intentionally and remain explicit. Prior predictive
previously used quadrature order 30, but does not calculate this integrated
likelihood; it now obtains the shared order 40 configuration. The general
Kiribati observation helper had defaults tau prior scale 0.2 and quadrature
order 30, unlike calibration's 0.3 and 40. Its defaults now match the
calibration specification.

The free parameters remain `beta`, `Lambda0`, `nu`, `omega`,
`detection_logitK`, and `r_SP`. Treatment-death observations remain the
2012–2023 cohorts, including the deliberate exclusion of 2024 from the
likelihood. Treatment CFR remains the posterior median from the binomial
treatment-death model. The sensitivity script retains its CFR scenarios; the
MAP-stability analysis explicitly requests the prior-median CFR to preserve
its earlier sensitivity question.

The calibrated projection workflow now loads one MAP result and validates the
same values it projects. It checks fixed values and re-evaluates all stored
likelihood components under the shared problem. Old results without run
metadata remain usable only when their parameter and likelihood tables match.
New fits write a small key/value `run_metadata.csv` recording method,
free/fixed values, priors, data tree and dirty state, solver/observation
settings, source commit and dirty state, seed and method controls, plus fit
diagnostics. MCMC pilot provenance is checked against its prior/fixed tables
and optional metadata.

Both Phase 1 likelihood values remain documented and reproduce:

| Parameter set | Joint log likelihood |
| --- | ---: |
| Historical inline / MCMC-start vector | -864.5012438813937 |
| Committed fitted MAP vector | -864.4918634037593 |

The older `-950.193495...` MLE reference is stale under the current
treatment-CFR construction and remains historical, not a current calibration
target. No recalibration or treatment-death assumption change was made.

## Files consolidated and downstream consumers

Removed the three maintained duplicate entry scripts:
`calibrate_six_parameter_map.jl`, `calibrate_six_parameter_mle.jl`, and
`mcmc_six_parameter_turing.jl`. Their capabilities are in `calibrate.jl`.
Likelihood-component calculation now lives in the package as
`calibration_likelihood_components`; the joint likelihood sums those same
components and returns `-Inf` for a non-finite component.

Prior predictive, posterior epidemiology, treatment-CFR sensitivity,
MAP-stability checks, and calibrated projections now source the shared
configuration. Distinct historical analyses remain for Phase 6 review:
four-parameter/initial-state calibration, recurrence and parameter-release
experiments, detection/profile experiments, and calibration comparison
scripts. Their scientific questions and dependencies should be assessed
before removal.

## Verification

- `julia --project -e 'using Pkg; Pkg.test()'`: passed, 5,761/5,761.
  Existing OrdinaryDiffEq deprecation warnings for `u_modified!` are emitted
  by the demographic callback.
- `julia --project scripts/DoddExtended/regression_baseline.jl`: passed,
  all 732 frozen values; reference was not regenerated.
- Real-data calibration integration test: passed, 29/29.
- Three-scenario contrast test `test/demography/growth_only.jl`: passed,
  18/18. The standalone deterministic projection script currently fails
  during setup because it requests notification counts for 2026, for which
  no counts exist; the focused scenario test exercises fixed, growth-only
  and projected demographies without this unrelated surveillance request.
- MAP one-iteration smoke: ran and wrote outputs; expected non-converged
  status at the explicit iteration cap; log likelihood `-896.6153329065833`.
- MLE one-iteration smoke: ran and wrote outputs; expected non-converged
  status at the explicit iteration cap; log likelihood `-864.5012438806066`.
- MCMC smoke: two chains, one warmup and two retained draws each; pilot
  provenance validation passed and four draws were written. Solver
  initialization emitted NaN warnings and the intentionally tiny sample
  cannot provide ESS/R-hat diagnostics. This confirms execution/output only,
  not sampler convergence or useful posterior exploration.
- Inference target check passed: the transformed Turing target matched the
  conditional posterior plus link Jacobian. The package objective continues
  to distinguish MAP (likelihood plus prior) and MLE (likelihood only).
- Both historical likelihood points above were checked against the shared
  problem. Treatment-death likelihood tests and frozen likelihood values
  remain unchanged.

The maintained `scripts/projections/calibrated.jl` uses posterior draws and
is computationally heavier than the deterministic three-scenario test; it
was not run end to end in this phase.

## Inventory change

Counts are physical lines and Julia files on disk, including nested files.
The Phase 4 report recorded 20 source files / 8,968 source lines, 67 analysis
scripts / 16,304 script lines, and 20 test files / 4,021 test lines. Current
counts after this phase are:

| Area | Phase 4 | Phase 5 |
| --- | ---: | ---: |
| `src/` Julia files / lines | 20 / 8,968 | 20 / 8,977 |
| `scripts/` Julia files / lines | 67 / 16,304 | 66 / 15,980 |
| `test/` Julia files / lines | 20 / 4,021 | 20 / 4,032 |

Line counts use recursive Julia-file counting, summing each file separately.
The three retired calibration scripts (846 lines) were replaced by one
unified script (about 430 lines), and consumer scripts shortened through
shared setup. The initial Phase 5 report mistakenly listed 13,480 script
lines and 3,193 test lines due to aggregating PowerShell's streamed
`Measure-Object -Line` output. Correct totals are 15,980 and 4,032. The latter
reflects eleven added test assertions; no test coverage was removed in Phase
5. Counts are an inventory aid, not a target.

## Remaining work and risks

The unified script deliberately retains some result-file writing and
diagnostic code in one file; Phase 6 can review whether this remains readable
after other analysis workflows are consolidated. Historical experiment
scripts, generated result families and result version control remain open
inventory items. The projection startup failure should be addressed when
projection data selection is reviewed, without inventing 2026 notifications.
Very short MCMC runs expose solver NaNs at proposed points; production
posterior quality still requires the existing longer diagnostics and is not
established by this smoke check.

No human decision blocks this phase. Review the shared specification,
retained historical analysis scripts, and projection data-year selection
before authorizing Phase 6. No merge to `main` was made.
