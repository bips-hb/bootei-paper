# Bundled Benzene data

`benzene_data.rds` contains analysis inputs, not fitted results. Load it with
`readRDS("benzene_data.rds")` from this directory. It contains six sex-by-dose
contrasts, each with integer binary matrices `Y0` (controls) and `Y1` (treated),
animal row identifiers, ordered endpoint names, organ labels and prevalences.
Cohort counts, selected organs, contrast summaries and source checksums are
included in the same object.

Source: NTP TR-289, experiment C55276, Benzene, Mouse/B6C3F1. The two original
P14 reports remain in this directory for reference; neither is read at runtime.

The inputs preserve the original preparation rules: chronic treatment groups
1--4 (50 animals per sex and dose), canonical organs/diagnoses, removal of
severity suffixes and metastatic deposits, organ selection by evaluability
with at least 30 complete animals per arm, and exclusion only of endpoints
constant in the pooled observed contrast. Animal identifiers/order and the
original saved endpoint order are retained. Resampling still uses whole animals.

| Contrast | Controls | Treated | Endpoints |
|---|---:|---:|---:|
| Male, 25 mg/kg | 43 | 34 | 203 |
| Male, 50 mg/kg | 43 | 40 | 223 |
| Male, 100 mg/kg | 43 | 39 | 210 |
| Female, 25 mg/kg | 42 | 33 | 186 |
| Female, 50 mg/kg | 42 | 37 | 196 |
| Female, 100 mg/kg | 42 | 31 | 192 |

The fixed inclusion threshold is stored as `min_complete = 30L`. Changing this
threshold requires preparing a new dataset; the analysis rejects a mismatch.
