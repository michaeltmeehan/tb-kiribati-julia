# TB Kiribati consolidation — Phase 2: Canonical data interface

Date: 7 December 2026  
Branch: `refactor/consolidation`

Phase 2 migrates maintained DoddExtended analyses to the processed CSV data
pipeline. It does not change epidemiological or statistical assumptions,
recalibrate the model, alter callback behavior, or remove Dodd/Ragonnet model
implementations.

## Data equivalence

The prior runtime arrays were compared cell-by-cell with their processed WPP
and Prem equivalents before the runtime files were removed. The current
`DemographicData` object and model-facing accessors were also compared over the
full 1950–2100 coverage.

| Input or constructed value | Shape / coverage | Maximum absolute difference | Relative to maximum reference value |
| --- | ---: | ---: | ---: |
| Population (legacy thousands) | 101 × 151 | 0 | 0 |
| Fertility ASFR | 45 × 151 | 1.11 × 10⁻¹⁶ | 3.40 × 10⁻¹⁶ |
| Mortality central death rate | 101 × 151 | 0 | 0 |
| Net migration (legacy thousands) | 151 | 0 | 0 |
| 96-age population accessor, including age 95+ | 96 ages × 151 years | 0 persons | 0 |
| Fertility accessor after 0.485 female fraction | 101 ages × 151 years | 5.55 × 10⁻¹⁷ | 3.50 × 10⁻¹⁶ |
| Mortality accessor | 101 ages × 151 years | 0 | 0 |
| Original contact matrix | 96 × 96 | 1.11 × 10⁻¹⁶ | 6.78 × 10⁻¹⁷ |
| Rebuilt fixed-2023 reciprocal matrix | 96 × 96 | 0 | 0 |

Projected and target population vectors matched exactly at integer and
fractional years 1950, 1970, 2023, 2023.75, 2024, 2050, 2099 and 2100. Existing
floor-year indexing, endpoint clamping and destination-year demographic event
timing are preserved. The processed loader stores persons and converts to the
model's existing thousands representation; accessors return persons. Ages
0–100 become 96 model classes, with population ages 95–100 summed into the
terminal class and the existing age-95 mortality convention retained.

The original contact matrix is the runtime default. It is recipient-age rows
by source-age columns, expanded evenly within each source age band, and remains
unnormalized in the data layer. `normalise_model_contacts` still scales its
mean row sum from 12.9228943 to 1 during model construction. The optional
fixed-2023 reciprocal matrix is rebuilt exactly from raw Prem contacts and
processed WPP population; its 16-band relative reciprocity residual is
`1.50 × 10⁻¹⁷`. Its pre-model-normalization mean row sum is 13.7790394. No
reciprocity adjustment or new correction factor was applied to current results.

The active surveillance files were already under `data/processed/surveillance/`
and were already read by the prior runtime parser. The migration keeps those
same files, row values, missing-value behavior, cohort definitions and
observation constructors. The canonical setup now loads each source once and
returns both the source notification table and its model-grouped observations.
The presentation input selects 144 WHO rows for 2007–2012 and expands the
existing `new_sp`, `new_sn`, and `new_ep` counts over the eight model age bands;
the before/after probability matrix difference is zero. The 2013/2015
notification discrepancies, 2006 presentation discrepancies and the 2024
`nrr_tx` treatment cohort remain recorded in [validation.md](data/validation.md).

The pre-migration comparison was run with
`scripts/data/compare_runtime_processed.jl`; this one-time bridge script was
removed after the legacy representations were retired. The permanent
`scripts/data/validate_demography.jl`, contact rebuild and data validation now
check raw-to-processed reproducibility.

## Canonical interface and workflows

Runtime paths are explicit under `data/processed/`; no recursive file search or
legacy fallback remains. The package loader is `TBKiribatiJulia.ProcessedData`.
For example:

```julia
using TBKiribatiJulia
include("scripts/common/kiribati_setup.jl")

inputs = setup_kiribati_data(
    start_year=1970,
    end_year=2026,
    output_years=2013:2024,
)
model = DoddExtendedTBModel(
    inputs.contact,
    inputs.presentation.presentation;
    reinfection=true,
)
```

`ProcessedData.load_demographic_data(; root)` builds the model-ready object;
`load_demography`, `load_contacts`, `load_surveillance`, and `load_estimates`
read named processed CSVs. The small positional
`load_demographic_data(root_or_data)` compatibility method also reads only the
processed files. `setup_kiribati_data` separates data objects from model and
calibration construction. It does not construct a classic Dodd model.
`setup_dodd_analysis` remains for the classic Dodd scripts and adds that model
only for those callers.

Migrated maintained workflows include:

- DoddExtended MAP, MLE and Turing MCMC calibration scripts.
- Prior predictive, posterior predictive and natural-history prediction.
- Calibration and detection diagnostics, initialization, and sensitivity
  analyses.
- Deterministic and calibrated demographic projections.
- The 732-value numerical regression generator and the real-data calibration
  integration test.
- Contact plotting and the package data-path tests.

The statistical settings in those workflows remain separate and unchanged.
This phase centralizes data construction only.

## Data preparation and repository cleanup

The authoritative inputs and rebuild chain are:

| Domain | Immutable source | Processed runtime input | Builder / validation |
| --- | --- | --- | --- |
| Surveillance and historical presentation | `data/raw/who/2026/` | `data/processed/surveillance/` | `build_surveillance.jl`, `build_estimates.jl`, `validate_data.jl` |
| Demography | `data/raw/wpp2024/` | `data/processed/demography/` | `build_demography.jl`, `validate_demography.jl` |
| Contacts | `data/raw/prem/` and processed WPP populations | `data/processed/contacts/` | `build_contacts.jl`, `build_reciprocal_contacts.jl`, `validate_data.jl` |

`build_demography.jl` preserves the existing WPP processing; validation
rebuilds each core processed column and compares all 11 numeric fields exactly
with maximum absolute and scaled relative differences of zero. The contact
rebuild conserved the 16×16 source band totals with error `8.88 × 10⁻¹⁶` and
matched the committed processed matrix exactly. The broad processed-data
validator passed 625/625 checks.

Removed redundant runtime representations and obsolete loaders:

- Root `data/population`, `fertility`, `mortality`, `migration`, and `contact`
  text arrays. Their consumers now use the canonical processed interface.
- Top-level `data-raw/`. It had no consumers; its 7,575 population rows and
  15,251 mortality rows were covered by canonical WPP data with exact matching
  values, and its 6,795 `fertility_rates` rows reproduced
  `pasfr × tfr / 100` within `1.11 × 10⁻¹⁶`. The raw WPP source and extraction
  metadata remain in `data/raw/wpp2024/`.
- The duplicate `scripts/data/check_processed_interface.jl`, now covered by
  registered data tests.
- The brittle `scripts/data/audit_legacy_dependencies.jl` text-scanning utility
  and its stale generated `results/data_audit/legacy_dependencies.csv`; the
  findings are now maintained as source-level notes in this report.
- The obsolete unregistered `test/test_contacts.jl`, which called removed
  `load_solomon_islands_contact_source`. Its source-band expansion, matrix
  orientation, normalization and model force-of-infection checks were migrated
  to `test/data/surveillance_paths.jl` and `test/models/mixing.jl`.

Retained `data/wpp2024/` because the obsolete standalone
`test/test_demography.jl` still names that 2025–2030 fixture. That test itself
errors on an unavailable legacy `DemographicSchedule` API before reaching the
fixture. Review its unique scientific checks and remove the fixture with the
remaining legacy demography test in Phase 3. Dodd, Ragonnet and their existing
tests remain present as required.

Before/after tracked Julia inventory (under `src/`, `scripts/` and `test/`):

| Category | Before Phase 2 | After Phase 2 |
| --- | ---: | ---: |
| Julia files | 172 | 169 |
| Julia source files (`src/`) | 69 | 69 |
| Julia scripts (`scripts/`) | 75 | 73 |
| Julia tests (`test/`) | 28 | 27 |
| Lines across those Julia files | 36,449 | 36,087 |

The counts use the Phase 1 reviewed commit as the before state and include
tracked Julia files in those three directories. The net reduction is three
Julia files and 362 lines; source-file count is unchanged.

## Phase 1 decisions carried forward

- Canonical runtime demography, contacts, surveillance and presentation come
  from the current processed datasets. The original contacts variant remains
  the DoddExtended default.
- Keep the existing MAP, MLE and MCMC result families and their separate
  configurations. No single calibration was selected or recalibrated here;
  the Phase 1 likelihood mismatch provenance remains documented in the Phase
  0/1 report.
- Keep the current exclusion of the 2024 treatment cohort from the treatment
  death likelihood input and preserve the `nrr_tx` definition used in the
  available years.
- Keep existing generated result families during this phase. Publication
  archival decisions are deferred until consumers and provenance are reviewed.

These choices preserve Phase 1's scientific baseline and do not expand the
scope into calibration or result consolidation.

## Verification

| Check | Result |
| --- | --- |
| Processed WPP rebuild validation | 11 numeric fields exact; 0 absolute and relative difference |
| Processed surveillance/demography/contact validator | 625/625 passed |
| Canonical data interface tests | 290/290 passed |
| Shared model mixing and contact-orientation tests | 19/19 passed |
| Contact source rebuild | source conservation error `8.88 × 10⁻¹⁶`; canonical matrix unchanged numerically |
| DoddExtended numerical reference | 732/732 passed; reference values were not regenerated |
| Registered package test suite | 9,878/9,878 passed in 2m36.3s; callback deprecation warnings remain |
| Real-data DoddExtended calibration integration | Still running after more than 47 minutes; no test output emitted. Julia process remained CPU-active at last check. |

The complete suite output is kept in local untracked `phase2-tests.log`; the
standalone calibration output is being captured in local untracked
`phase2-calibration-integration.log`. The real-data integration result is
inconclusive in this environment; the registered suite and regression fixture
both passed.

## Remaining Phase 3 work and risks

- The standalone classic demography test and `data/wpp2024/` fixture remain
  obsolete and need a final scientific-coverage review before removal.
- `load_contact_matrix(path)` and the old Dodd/Ragonnet/model interface remain
  available for staged compatibility; no active DoddExtended workflow calls
  the whitespace contact loader.
- Callback API deprecation warnings at `src/simulation/simulate.jl:133` remain
  unchanged from Phase 1.
- Result artifacts still span distinct calibration eras and need separate
  provenance review before archival or deletion.
