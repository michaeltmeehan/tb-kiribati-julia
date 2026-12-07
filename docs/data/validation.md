# Data validation and known inconsistencies

## Surveillance

### National versus age-specific notifications

| Year | Age-specific total | National total | Difference |
| ---- | -----------------: | -------------: | ---------: |
| 2013 |                410 |            407 |         +3 |
| 2015 |                516 |            496 |        +20 |

These discrepancies occur in the WHO source fields and are not corrected during processing.

### Historical presentation, 2006

| Category | Sum of age records | Reported national total | Difference |
| -------- | -----------------: | ----------------------: | ---------: |
| `new_sp` |                125 |                     129 |         −4 |
| `new_sn` |                103 |                     117 |        −14 |

The 2007–2012 records are retained for analyses of historical age-specific presentation, excluding the inconsistent 2006 records.

### Treatment outcomes

The reconstructed main treatment cohorts balance exactly against the sum of recorded outcomes.

The 2024 cohort uses `nrr_tx`, whereas earlier years use `newrel`. The change in reporting definitions is preserved.

### Reporting changes

- Historical and modern pulmonary classification systems differ.
- The 2024 childhood notification observations include an aggregated 0–14 category.
- National and age-specific WHO incidence estimates may differ slightly because of estimation and rounding.

## Demography

The processed WPP2024 inputs were compared cell-by-cell with the previously
used runtime arrays before the legacy arrays were retired. Runtime object
construction was also compared over the full year range, including 96-age
population aggregation and projected-demography target populations.

| Runtime input | Dimensions | Maximum absolute difference | Relative to largest reference value |
| --- | ---: | ---: | ---: |
| Population, thousands | 101 × 151 | 0 | 0 |
| Fertility ASFR | 45 × 151 | 1.11 × 10⁻¹⁶ | 3.40 × 10⁻¹⁶ |
| Mortality central death rate | 101 × 151 | 0 | 0 |
| Net migration, thousands/year | 151 | 0 | 0 |
| 96-age population accessor | 96 × 151 annual outputs | 0 persons | 0 |
| Fertility accessor after female fraction | 15,251 age-years | 5.55 × 10⁻¹⁷ | 3.50 × 10⁻¹⁶ |
| Mortality accessor | 15,251 age-years | 0 | 0 |

All projected and target population vectors matched exactly at 1950, 1970,
2023, 2023.75, 2024, 2050, 2099 and 2100. Fractional-year population and rate
accessors retain their current floor-year lookup and endpoint clamping.

Processed population and migration are stored in persons; `DemographicData`
stores them in thousands, and accessors convert them to persons. Fertility is
reconstructed as `TFR × percentASFR / 100`; the existing 0.485 female fraction
is applied by the fertility accessor. Mortality values are annual central
death rates. Source ages are 0–100; the 96-class model sums population ages
95–100 into its terminal 95+ group and uses the age-95 mortality rate for that
terminal model class. All demographic rates remain indexed by the destination
calendar year at the existing demographic event. No transformation changed.

The comparison verifies faithful reproduction, not epidemiological optimality.

## Contacts

The canonical processed original Prem matrix reproduces the previous 96×96
runtime matrix with maximum absolute difference `1.11 × 10⁻¹⁶` and maximum
difference relative to the largest element `6.78 × 10⁻¹⁷`. Rows remain recipient
ages and columns source ages. The 16-band source matrix is expanded evenly over
single-year source ages (the 75+ source band is split across model ages 75–95).
Processing does not normalize or reciprocity-adjust the original matrix.

The stored 2023 reciprocal 16-band and 96-age matrices were rebuilt from the
raw Prem matrix and canonical processed WPP population. The stored and rebuilt
96-age matrices are identical; the 16-band population-weighted reciprocity
error relative to the largest contact flow is `1.50 × 10⁻¹⁷`. Model mixing
normalization is a separate operation: it scales the original matrix's mean
row sum from `12.9228943` to `1`, and the fixed-2023 corrected matrix's from
`13.7790394` to `1`.

The reciprocity-corrected matrix satisfies population-weighted reciprocity at the original 16-age-group resolution.

For the fixed-2023 correction:

- Relative Frobenius difference from the original: 14.34%.
- Original mean row sum: 12.923.
- Corrected mean row sum: 13.779.

The correction changes the assumed contact pattern and is not the default
runtime input. Existing DoddExtended results use the original matrix; no
correction factor was applied during migration.

The original matrix remains available for sensitivity analysis.

## Validation policy

Discrepancies attributable to source data should be recorded, not silently adjusted.

Automated tests should distinguish structural errors, missing observations, inconsistent totals and scientifically recognised source discrepancies.
