# TB Kiribati consolidation — Phase 3: Retire legacy models

Date: 8 December 2026  
Branch: `refactor/consolidation`

Phase 3 removes the classic Dodd and Ragonnet implementations and keeps the
package focused on DoddExtended. No epidemiological equations, statistical
assumptions, calibration values, treatment-death definitions, contact-matrix
selection, demographic callback behavior or cohort initializer algorithm were
changed.

## Removals and retained functionality

- Removed the Dodd and Ragonnet model source trees, model-specific calibration
  and diagnostic scripts, Ragonnet equivalence script, classic example, model
  tests and exports. Removed the superseded archived framework and Ragonnet
  implementations and the obsolete statistical calibration copies; Git
  history remains their archive.
- Removed the formal `AbstractTBModel` base contract and its generic runtime
  validation. DoddExtended remains the only supported epidemiological model.
  `StateLayout` remains because it explicitly separates living compartments
  from cumulative event counters. Synthetic fixtures exercise reusable
  numerical mechanics without constituting additional supported models.
- Retained `PreparedSimulation`, workspaces, ensembles and automatic
  differentiation. Prepared solves avoid rebuilding ODE setup during
  calibration; ensembles support posterior uncertainty propagation; the
  numerical type path preserves ForwardDiff values.
- Retained `AbstractDemography` and all three scenario types. Fixed
  `EquilibriumDemography` is still used for the fixed-population projection
  contrast; `GrowthOnlyDemography` and `ProjectedDemography` are also retained.
- Removed epidemiological `equilibrate` burn-in and its stationarity checks.
  These were not used by the cohort-based DoddExtended initializer or
  maintained analyses. The initializer itself is unchanged. Fixed demographic
  scenarios and their projection use are not burn-in functionality.
- Removed `setup_dodd_analysis`, the whitespace contact loader, the positional
  demographic-loader compatibility method, unused contact aggregation, the
  classic model-comparison utility and the stale `data/wpp2024/` fixture.
  Canonical `ProcessedData` loaders remain. Matrix validation remains for
  contact visualization.
- Removed 34 orphaned generated artifacts under `results/Dodd/` (about 10 MB).
  A repository-wide search found no remaining consumers; DoddExtended results
  required by maintained workflows and the regression baseline remain.
- Removed the unused generic `compare_calibrations` and `likelihood_ratio`
  helpers. Kept the calibration fit hierarchy because shared MAP/MLE
  reporting, visualization and diagnostics use it.

## Tests and runtime

The old standalone demography test failed before exercising its checks because
it referenced removed legacy APIs and `data/wpp2024/`; both were reviewed and
removed. Its unique population conservation, ageing, mortality and
reconciliation checks remain in registered DoddExtended/shared demography
tests. Dodd-versus-Extended transition-equivalence tests were removed because
the retired model is no longer maintained; DoddExtended event identities,
output aggregation and end-to-end checks remain.

The standalone real-data calibration integration test previously performed
three repeated 56-year simulations for the same parameter draw. It now performs
one full-output simulation and checks all likelihood and diagnostic quantities
from that result. Fast calibration tests retain selected-output and invalid
year checks. The original Phase 2 run remained CPU-active for over 47 minutes
without emitting test output. In Phase 3, the default Rosenbrock finite-
difference solver diagnostic was stopped after about 14 minutes without
completing; Windows reported roughly 43 aggregate CPU minutes across its
threads. Maintained calibration scripts and the numerical regression explicitly
use `Tsit5()`. The standalone test now uses that same solver with the unchanged
default tolerances; it passed 29/29 in 49.3 seconds of test time (221.8 seconds
including Julia startup and compilation).

## Inventory and verification

Compared with the Phase 2 reviewed state, Julia files under `src/`, `scripts/`
and `test/` changed from 69 / 73 / 27 (169 total) to 55 / 67 / 20 (142 total).
Total lines across those files changed from 36,087 to 30,428. This is a net
reduction of 27 files and 5,659 lines. Counts include all `.jl` files in these
three trees and do not include documentation or data.

| Check | Result |
| --- | --- |
| Registered package suite | 5,755/5,755 passed in 2m04.6s, including growth-only and observation-model checks |
| DoddExtended numerical regression | 732/732 passed; frozen reference values unchanged |
| Reduced real-data calibration integration | 29/29 passed; 49.3s test time, 221.8s command time including startup/compilation |
| Added three-scenario projection test | 18/18 passed standalone |
| `git diff --check` | Passed |


## Remaining review items

- No active source, script or test depends on classic Dodd, Ragonnet,
  `setup_dodd_analysis`, the whitespace contact loader, the positional
  demographic-loader compatibility method, or `data/wpp2024/`. The remaining
  mentions are historical phase reports and are intentionally retained as
  audit provenance.
- The technical appendix contains historical descriptions of a pre-DoddExtended
  implementation and epidemiological burn-in. Treat it as a dated historical
  document until its scientific claims and publication status are reviewed.
- Phase 4 should consolidate the many DoddExtended analysis scripts and
  calibration settings, review generated result provenance, and update or
  retire stale publication documentation after scientific owner review.
