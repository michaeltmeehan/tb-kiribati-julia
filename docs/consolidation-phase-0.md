# TB Kiribati consolidation — Phase 0 audit and Phase 1 baseline verification

Date: 7 December 2026  
Branch: `refactor/consolidation`  
Baseline commit: `62f56336a260793ce561dc7ae575bd24fe0fa107`

This report records the repository state before Phase 1. No model, likelihood,
data-processing, or scientific assumptions were changed in Phase 0.

## Branch and working tree

- Initial working tree was clean on `main` (`## main...origin/main`).
- `git fetch origin` succeeded; local `main` and `origin/main` both resolved to
  `62f56336a260793ce561dc7ae575bd24fe0fa107`.
- Created and switched to `refactor/consolidation` at that commit.
- No existing changes were discarded. Phase 0 additions are this report, the
  deterministic baseline generator, and its compact CSV reference.

## Test status

Command: `julia --project -e "using Pkg; Pkg.test()"`.

### Complete suite run

On the reviewed Phase 0 baseline,
`julia --depwarn=no --project -e 'using Pkg; Pkg.test()'` completed with exit
code 0. The summary was `TBKiribatiJulia model domain | 9586 9586 2m30.4s`;
Pkg wall time was 169.2 seconds. Full output, package status and warnings are in
local untracked `phase1-tests.log`. The parent's `--depwarn=no` was not
propagated to Pkg's test subprocess: the log contains 18 repeated
`u_modified!(i::DEIntegrator, bool)` deprecation blocks. They originate at
`src/simulation/simulate.jl:133` in the demographic callback, including classic
Dodd/Ragonnet and generic test models, sometimes during AD. Callback behavior
was not changed.

`test/runtests.jl` includes 20 test files in grouped testsets. Tracked tests not
included there:

| File | Result | Classification |
| --- | --- | --- |
| `test/test_dodd_extended.jl` | 199 pass, 3 fail, 1 error: old state size, detection and nested-parameter expectations. | Obsolete duplicate; current broader `test/models/dodd_extended.jl` is registered. |
| `test/test_dodd_extended_equivalence.jl` | 2 errors; accesses nonexistent `extended.reference` and old nested parameters. | Obsolete Dodd-vs-Extended transitional comparison. |
| `test/inference/dodd_extended_calibration.jl` | Passed, 35/35 in 21m17s (direct standalone run; 1285s wall). | Retain as an expensive real-data integration test; it checks four likelihood parts including treatment deaths. Consider a scheduled slow-test tier. |
| `test/data/surveillance_paths.jl` | Passed. | Retain/migrate to canonical data-interface tests; `legacy_*` assumptions must move with the approved data migration. |
| `test/demography/growth_only.jl` | Passed. | Retain/migrate to registered demographic projection tests. |
| `test/scripts/observation_models.jl` | Passed, 8/8. | Migrate to likelihood configuration coverage; currently duplicates package defaults. |
| `test/test_contacts.jl` | Error: calls absent `load_solomon_islands_contact_source`. | Migrate useful source/reference assertions to the current contact pipeline, then remove obsolete API test. |
| `test/test_demography.jl` | Error before tests: `DemographicSchedule` is not defined in `Main`. | Obsolete legacy API; retain unique scientific checks in current demography tests. |
| `test/test_model.jl` | Error before tests on missing classic Dodd API. | Obsolete classic Dodd API test. |

The formal test groups registered today still include Ragonnet, generic model
interfaces, ensemble/prepared simulation, generic calibration optimisers, and
output dispatch. These should not all be dropped automatically: demography,
ODE counters, projection comparisons, NB2/quadrature, calibration likelihood,
and regression behavior remain scientifically important. Tests for legacy-only
model contracts can be archived after the DoddExtended baseline is accepted.

## Numerical baseline

Added `scripts/DoddExtended/regression_baseline.jl` and
`test/reference/doddextended_baseline.csv` (732 scalar values; 733 CSV lines
including the header). Reproduce and
verify with:

```powershell
julia --project scripts/DoddExtended/regression_baseline.jl
```

To deliberately refresh after a reviewed scientific change:

```powershell
$env:TB_BASELINE_WRITE = "1"
julia --project scripts/DoddExtended/regression_baseline.jl
```

The Phase 0 reference contained 333 scalar values. The generator loads the
current shared setup, WHO historical presentation
(2007–2012), 96-age DoddExtended with reinfection, projected WPP demography,
annual random-effect NB2 observation model (quadrature order 40), and the
current notifications, recurrence, site, and treatment-death cohorts. It stores
milestone-year historical population and epidemiology, national and eight-band
2023 notifications, incidence/mortality and per-100,000 rates; initial state
and selected constructed parameters; all four likelihood components, joint
likelihood, prior and posterior; and 2050 fixed/growth-only/projected scenario
summaries and contrasts.

Parameter sets:

1. Current prior medians plus `extended_fixed_parameters()`, `sigma_obs=0.30`,
   `tau_year=0.18`, and the conjugate treatment-CFR posterior median.
2. Committed six-parameter MAP starting values from
   `results/DoddExtended/six_parameter_map/parameters.csv`.
3. Committed fitted values from the same file, with all other values held at
   the script's fixed medians.

Phase 1 extends the generator to
check cohort-to-population matching and per-age RHS population/death balance,
historical eight-band population trajectories, 2023 age-specific incidence,
notifications and deaths, projected eight-band population trajectories, and
treatment-death likelihood at `treatment_cfr=0.04` and `0.08`. Existing correct
reference values remain fixed. The former `initial_population` entry summed
susceptible states only; it is renamed `initial_susceptible`, with actual total
population and the maximum cohort-to-demography residual stored separately.
Write mode refuses changed established values unless
`TB_BASELINE_ALLOW_UPDATE=1` is explicitly set. Annual and age-specific
epidemiology tolerances are 1e-7 absolute; construction summaries 1e-8;
population and projection summaries and contrasts 1e-5 (plus 1e-8 relative).
Verification passed: `DoddExtended baseline passed: 732 values`.
The baseline captures deterministic point trajectories rather than posterior
draws; seeded posterior sampling is a separate future check.

### Verification environment

- Julia `1.13.3` (Windows x86_64).
- Test environment package versions from the captured Pkg status include
  DifferentialEquations `8.0.3`, OrdinaryDiffEq `7.6.0`, SciMLBase `3.56.1`,
  ForwardDiff `1.4.6`, Distributions `0.25.131`, Optim `2.2.2`, CSV `0.10.17`,
  DataFrames `1.8.2`, and Turing `0.49.0`.
- Numerical regression generator explicitly uses `Tsit5()` and quadrature order
  40. It relies on `prepare_simulation` defaults `abstol=1e-8` and
  `reltol=1e-6`; no alternate tolerances are passed. The map calibration and
  calibrated projection scripts also explicitly use `Tsit5()` with these
  prepared-simulation tolerances and quadrature order 40.
- The standalone DoddExtended calibration integration test differs: quadrature
  order 20 and the package default solver (`AutoTsit5(Rosenbrock23(...))`).
- The repository `Manifest.toml` is ignored and untracked; Pkg.test generated
  an isolated temporary test environment. `Project.toml` compat ranges do not
  lock the full dependency graph. For reproducible research, commit a Julia
  Manifest generated from the intended Julia version after the dependency set
  is consolidated; this adds no runtime dependency and pins transitive packages.

Treatment-death result at the fitted set: `-46.048861292596726`. The MAP
component table reproduces `notifications=-596.2191842655458`,
`recurrence=-104.73069408655998`, `site=-117.4931237590569`, and total
`-864.4918634037593`. Treatment deaths are a constant data-only term for this
parameter set because `treatment_cfr` is fixed to its conjugate posterior
median; the reference still checks the term is present and the combined
likelihood equals the component sum.

### Calibration reference provenance (Phase 1)

The two likelihood values are both reproducible. The value
`-864.5012438813937` is produced exactly by the six parameter values still
inline in `scripts/projections/calibrated.jl` under the current likelihood
configuration. The value `-864.4918634037593` is produced exactly by the newer
fitted values in `results/DoddExtended/six_parameter_map/parameters.csv` under
that same configuration. Git history identifies the divergence in commit
`31461a4` (`Fixed deaths calibration`, 7 December 2026): the change updated the
MAP fit/results and treatment CFR from `0.026618319...` to the cohort-based
posterior median `0.061060494...`, and changed the expected check from the
previous run's `-950.193495...` to `-864.501243...`; the projection script's
inline six-parameter vector was not updated, while downstream projection code
was changed to read the newly committed parameter table. Thus the guard checks
the old MAP vector and the projection reads the new MAP vector. This is a stale
guard/table pairing, not rounding, a solver difference, data revision, or a
failure of the retained treatment-death likelihood. Keep both values as
historical provenance; correcting the script is outside this Phase 1 audit.

### Existing calibration inconsistencies

- `scripts/projections/calibrated.jl` hard-codes expected MAP log likelihood
  `-864.5012438813937`; the committed six-parameter MAP component CSV and a
  fresh calculation from its listed fitted values give `-864.4918634037593`.
  Difference: about `0.00938048`. Do not update either silently; likely causes
  include calibration table/input-version drift or a stale reference.
- `results/DoddExtended/six_parameter_mle/parameters.csv` contains a different
  fitted point, including `beta=41.028...` and `r_SP=10.040...`; its component
  file reports total `-863.0291141475315`. This is a distinct MLE run, not the
  MAP reference. Treat both outputs as separate historical fits until provenance
  and intended active calibration are agreed.
- The older `current_calibration` artifacts use parameters and fixed
  assumptions absent from the current six-parameter workflow; they should not
  be called current without a dated configuration/provenance record.
- The standalone test `test/inference/dodd_extended_calibration.jl` constructs
  site observations through 2025 whereas the principal calibration scripts use
  site rows through 2025 but the observation years are also constrained to
  `<2026`; this is compatible. Its default solver/config differs from the
  current explicit Tsit5, quadrature order 40 scripts, so it is a broad
  integration check rather than an exact fit reproduction.

## Repository inventory and classification

The repository has 588 tracked files. The following is a functional inventory;
individual generated files remain traceable with `git ls-files` and the
committed manifest `data/metadata/file_manifest.csv`.

| Area | Classification | Phase 0 disposition |
| --- | --- | --- |
| `src/models/DoddExtended/` | Active and essential | Sole supported epidemiological model; retain equations, parameters, initial conditions, presentation handling, and outputs. |
| `src/demography/`, `src/mixing/`, `src/data/` | Active, partly fragmented | Retain required age demography, contact normalization, source-data reading and validated observation construction; unify their runtime data interface. |
| `src/simulation/`, `src/outputs/`, `src/projections/` | Active, fragmented | Retain ODE solve, annual counters, extracted outputs and three scenario contrasts; assess if generic wrappers/ensemble behavior are actually used. |
| `src/inference/` | Active, fragmented/overlapping | Retain notification likelihood, annual random effect/quadrature, recurrence, site and treatment deaths, MAP/MLE/MCMC only as supported scientific workflow requires; consolidate prediction/calibration/diagnostic routes. |
| `src/visualisation/`, `src/analysis/` | Active but over-distributed | Keep plots needed for final paper and recurring predictive/calibration checks; move one-off diagnostics to archived analyses or remove after outputs are classified. |
| `src/models/Dodd/`, `src/models/Ragonnet/`, root `archive/legacy_*`, `scripts/Dodd/`, `scripts/Ragonnet/` | Historical/obsolete | Dodd and Ragonnet are not ongoing models. Retain only temporary scientific equivalence/regression evidence; remove implementation and dispatch after validation. |
| `src/models/abstract.jl`, `StateLayout`, abstract demography, generic dispatch | Unnecessary abstraction candidate | Single model supports direct concrete functions/structures unless a documented independent use remains. Preserve real age-demography scenarios, not an extensibility interface for more epidemiological models. |
| `scripts/DoddExtended/` (~40 scripts), `scripts/data/` (~20), projections and diagnostics | Active but unnecessarily fragmented | Consolidate into 4–10 maintained entry points: calibration, prior predictive, posterior predictive/diagnostics, historical fit, projection, data validation/rebuild, and possibly publication figures. Keep rare forensic scripts in `archive/` with provenance. |
| `results/`, `figs/`, `output/` | Generated/reproducible mixed with historical | Keep only outputs needed to reproduce/check publication claims and small calibration provenance; move bulky chains, duplicated exploratory plots/tables, old fits and intermediate runs out of active tree after archiving decisions. |
| `data/raw/` | Canonical source inputs | Retain WHO 2026 export, WPP2024 source export, Prem 16×16 input and provenance metadata; immutable. |
| `data/processed/` | Reproducible processed data | Retain canonical processed surveillance and WPP2024/contacts tables, source validation, and build scripts; convert runtime readers before deleting legacy inputs. |
| Root `data/population`, `fertility`, `mortality`, `migration`, `contact/` | Runtime-active but duplicated/legacy format | Current setup and model readers still depend on them. They cannot be removed until source readers switch and numerical identity is checked. `scripts/common/kiribati_paths.jl` currently calls these `legacy_*`. |
| `data/wpp2024/`, top-level `data-raw/` | Uncertain, likely older duplicate inputs | Compare checksums and arrays to `data/raw/wpp2024` and `data/processed/demography`; locate every consumer before moving. |
| `validation/`, `validation/reference/` | Active scientific provenance | Retain demographic/contact validation references and R export script until equivalence is preserved. |
| `tex/`, `doddextended_history.txt`, old `examples/`, root `archive/` | Historical/documentation | Retain source history and thesis/technical appendix if cited; exclude generated TeX intermediates/PDF from active output only after confirming archival policy. `examples/tmp.txt` is obsolete. |
| `docs/data/` | Active, partly stale | Preserve definitions/provenance/source discrepancy records; revise claims after canonical runtime inputs are fixed. General README describes old Dodd package and is stale. |

### Dependencies and justified retained behavior

The root module includes every model implementation and dispatch-specific
output. `AbstractTBModel` feeds generic simulation, state layout, preparation,
projection, output extraction and calibration. **Correction:** the current
`DoddExtendedTBModel` definition has no `reference` field. The test suite has
an old Dodd reference model and migration-equivalence helpers, but that is not
a runtime `DoddExtendedTBModel.reference` dependency. Ragonnet has model files and tests but does not appear in
the supported calibration/projection paths. Remove those dependencies in
sequence: baseline DoddExtended; make direct concrete paths; retain equivalence
checks temporarily; remove legacy source and exports; then pare dependencies
and tests. Generic age-group demographic scenarios are still scientifically
used and are distinct from multi-model dispatch.

### Duplication and workflow overlap

- Calibration MAP, MLE, initial, recurrence, sensitivity, prior predictive,
  posterior predictive, and projections each reconstruct near-identical model,
  surveillance cohorts, priors, fixed natural-history medians, treatment-CFR
  posterior, observation model, and solver. Several subtly differ in ranges,
  quadrature order and parameter release. Make one authoritative named config
  that records these choices; preserve intentional sensitivity changes as
  explicit overrides.
- `scripts/common/kiribati_setup.jl` constructs a classic `DoddTBModel` and
  outputs to `results/Dodd`, despite being imported by DoddExtended scripts.
  It loads historic notification CSV separately from `load_kiribati_surveillance`.
- `scripts/common/observation_models.jl` duplicates observation-model logic
  also present in package inference. Decide which version is authoritative.
- Calibration diagnostics, likelihood audit, profiles, treatment CFR
  sensitivity, predictive scripts and projection scripts often each simulate
  or derive overlapping annual outputs. Build shared outputs once per analysis
  execution and write only explicitly required tables/figures.
- DoddExtended has several first-generation, MAP, MLE, Turing, parameter-release,
  and follow-up outputs. The fit configuration and result provenance are not
  consistently stored beside each result.

### Actual input lineage

Current model workflow:

1. `scripts/common/kiribati_setup.jl` uses `kiribati_paths.jl`.
2. `load_demographic_data` reads text files from root `data/` (`population`,
   `fertility`, `mortality`, `migration`).
3. `load_contact_matrix` reads `data/contact`.
4. `load_kiribati_surveillance` reads `data/processed/surveillance/` tables;
   DoddExtended presentation reads the processed historical type table there.
5. Calibration consumes age notifications, national totals, recurrence, site,
   treatment outcomes and presentation. WHO burden/age incidence estimates are
   not in the current principal MAP likelihood (scripts explicitly state this).
6. Projection consumes the `DemographicData` read through the same root
   legacy text files; its intended target is WPP2024 population trajectories.

`data/raw/who/2026`, `data/raw/wpp2024`, and `data/raw/prem` plus their processing
scripts/provenance are the canonical rebuild sources. `data/processed/` has
independently processed WPP/contact CSV tables and the surveillance CSVs, but
the active model does not yet read the demographic/contact CSV interface.
`data/wpp2024/` appears to be a CSV copy of processed WPP data; `data-raw/`
contains a more legacy demographic representation; and root extensionless
demographic arrays are what current runtime uses. Neither the active location
nor naming alone establishes which copy can be removed. Compare checksums and
`DemographicData` values before consolidating, and preserve current runtime
values exactly.

### Initialisation clarification

Current `src/models/DoddExtended/initial_conditions.jl` constructs each age
cohort from a 9-state constant transition generator and propagates it with
uniformisation, conditioning on survival from TB death and scaling to the
observed population at the requested year. The active calibrated projection
workflow starts a historical simulation from this cohort-based state and uses
its terminal state; it does not run a 1800-to-projection burn-in. The README's
long burn-in examples and some classic Dodd examples are stale and must not be
mistaken for current DoddExtended initialization. Retain cohort initialization
and the equality of projection initial states; remove obsolete burn-in guidance
when documentation is refreshed.

### Phase 1 audit corrections

- The Phase 0 reference had 333 data records (334 lines with header); this
  expanded Phase 1 reference has 732 records. An earlier report count of 501
  was stale.
- The baseline's original `initial_population` row was mislabeled: it summed
  only susceptible states. The strengthened baseline preserves its number under
  `initial_susceptible` and adds separately computed total living population
  and maximum cohort-to-demography error. Other established reference values
  remain unchanged during this extension.
- No `DoddExtendedTBModel.reference` field exists. Historical Dodd-equivalence
  tests mention `extended.reference`, but this does not establish a field on
  the current DoddExtended model and should be reviewed separately as migration
  coverage.
- Burn-in statements in README and old Dodd documentation are stale for the
  current DoddExtended cohort-based initializer and conflict with the approved
  decision. See initialisation clarification above.
- Standalone omitted-test outcomes are in the untracked local
  `phase1-omitted-tests.log`; the three applicable fast files passed (surveillance
  paths 14/14, growth-only demography 13/13, observation defaults 8/8). Three
  stale tests errored before useful completion, and the duplicate DoddExtended
  unit file had 199 passes with 3 failures and 1 error due to stale expectations.

## Proposed target architecture

```text
TBKiribatiJulia/
├── Project.toml
├── README.md                         # current scientific scope and reproduce steps
├── docs/
│   ├── model.md                       # equations, states, assumptions, units
│   ├── data.md                        # provenance, definitions, validation discrepancies
│   └── consolidation-phase-0.md
├── data/
│   ├── raw/{who/2026,wpp2024,prem}/   # immutable sources and metadata
│   └── processed/{surveillance,demography,contacts}/
├── src/
│   ├── TBKiribatiJulia.jl
│   ├── data.jl                         # one canonical loader/validation interface
│   ├── demography.jl                   # required population rates and scenarios
│   ├── contacts.jl
│   ├── model.jl                        # DoddExtended states, parameters, dynamics
│   ├── initial_conditions.jl
│   ├── simulation.jl                   # solve plus demographic callbacks
│   ├── outputs.jl                      # counters, annual and age aggregation
│   ├── observations.jl                 # observations and four likelihood components
│   ├── calibration.jl                  # one configuration, prior/MAP/MLE/MCMC as retained
│   ├── predictions.jl                  # prior/posterior prediction and diagnostics summaries
│   ├── projections.jl                  # three demographic scenarios and contrasts
│   └── figures.jl                      # only publication/maintained figures
├── scripts/
│   ├── build_data.jl                   # rebuild/validate processed sources
│   ├── calibrate.jl
│   ├── prior_predictive.jl
│   ├── posterior_predictive.jl
│   ├── diagnostics.jl
│   ├── projections.jl
│   ├── publication_figures.jl
│   └── regression_baseline.jl
├── test/
│   ├── runtests.jl
│   ├── unit/                           # model, data, demography, likelihood
│   ├── integration/                    # historical fit and projections
│   └── reference/doddextended_baseline.csv
└── results/                            # minimal, documented, reproducible outputs
```

This keeps about 12–20 source files and 4–10 maintained scripts, without
prescribing extra modules or generic plugin points. The eventual implementation
may use fewer/more files where scientific concepts stay clearer.

## Dependency-aware implementation sequence

1. **Freeze the baseline:** run and capture the full test suite on this branch;
   register every applicable omitted test; document actual failure and warning
   output. Check the numerical script and keep the compact reference.
2. **Decide calibration identity:** select the authoritative fitted state and
   whether MAP, MLE, or posterior sampling is the primary inferential result.
   Record all fixed values, year windows, observation distributions, quadrature,
   solver tolerances and versions. Resolve the `-864.5012` versus `-864.4919`
   mismatch without overwriting history.
3. **Unify data access:** compare raw → processed → runtime arrays and checksums;
   define a single loader for WPP, Prem, and WHO processed surveillance. Switch
   consumers while running data/contact/demography and numerical regression
   tests. Only then mark duplicate input copies removable.
4. **Make DoddExtended concrete:** remove the model interface and legacy Dodd
   implementation dependencies using direct DoddExtended construction; compare the
   baseline and retain a narrow state/equation equivalence test only if it
   protects a scientifically meaningful prior behavior.
5. **Retain only required numerical machinery:** preserve age demography,
   callback timing, annual event counters, extraction, likelihood terms,
   optimisation/sampling methods actually used, three projection scenarios and
   their paired contrasts. Remove unused ensembles, model comparison, generic
   output dispatch and exported functions only after repository-wide consumer
   checks.
6. **Consolidate workflow configuration:** implement one calibration data/config
   construction path, then route calibration, prior predictive, posterior
   predictive, diagnostics and projection scripts through it. Keep explicit
   named overrides for deliberate analyses.
7. **Archive/remove scripts and outputs:** classify each result against a paper
   figure/table, calibration provenance, or reproducibility check. Archive
   one-off history and remove only demonstrably regenerated duplicate artifacts.
8. **Update docs/dependencies:** revise README and data pipeline docs; pare
   packages based on actual imports; run tests and numerical reference on a clean
   checkout. Do not merge to `main` as part of this work.

## Risks and decisions for review

Scientific risks: treatment-death conditioning/reporting windows; 2024 cohort
definition exclusion; annual random-effect and quadrature choices; age bands and
one-year age contact expansion; contact-matrix reciprocity/normalisation;
initial-state burn-in and demographic callback ordering; incidence/death counter
definitions; fixed versus growth-only versus projected scenario contrasts;
which WHO data are calibration observations versus external validation.
Retain each assumption in documentation and references while moving files.

Technical risks: active input files are named legacy; current test run is
expensive/noisy and incomplete; callback API deprecation; packages are broad;
committed generated results include multiple incompatible calibration eras;
workflow scripts do not all record exact source commit or solver tolerances.

Human decisions before implementation:

1. Which calibration state/configuration is authoritative (the six-parameter
   MAP, its related MLE, the Turing posterior, or a newer result), and should
   legacy calibration tables remain in the repository as archived evidence?
2. Should the `data/processed` WPP/contact CSV files become runtime canonical,
   or should the root extensionless arrays be kept as canonical inputs and the
   newer processing pipeline reduced? Any data move must preserve actual arrays.
3. Which existing result families and technical appendix are required as
   publication/supplementary provenance, versus safe to move out of the active
   tree?
4. Is the 2024 treatment cohort exclusion and its current treatment-death
   likelihood a permanent scientific choice? The source processing notes the
   change to `nrr_tx`; current observation construction defaults to excluding
   2024.

Phase 0 ends here; Phase 1 should wait until this audit, baseline run status, and
these decisions are reviewed.
