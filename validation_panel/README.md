# Prospective plant validation panel

[Results](RESULTS.md) currently contain **zero assessed assays**. The
[computational benchmarks](../benchmarks/RESULTS.md) and synthetic unit tests
provide no empirical calibration of rank, specificity or risk. The method
below was defined without consulting prospective observations. No prediction
weights or thresholds were fitted.

## Versioned inputs and outputs

From the repository root, regenerate the empty report with

```sh
python benchmarks/validation_analysis.py --manifest validation_panel/manifest.example.json --markdown validation_panel/RESULTS.md
```

The public example is a legacy schema 1.0 inventory. Its existing primer
hashes are checked. Legacy inventories can list pending and excluded assays.
Assessed rows require schema 1.1 prospective locks. Never upgrade historical
observations by retrospectively freezing their predictions.

For schema 1.1 the [synthetic draft fixture](../tests/test_validation_panel.py)
shows the JSON structure using sentinel data. The commands below refer to
local records. Keep private inputs, observations and generated reports out of
this public repository.

```sh
python benchmarks/validation_analysis.py --manifest draft.json --freeze locked.json
python benchmarks/validation_analysis.py --manifest observations.json --csv events.csv --markdown report.md
```

1. Freeze a complete, pending inventory with no outcomes. The destination
   must be new. Retain an independently versioned copy of the snapshot.
2. In a copy (`observations.json`), only `assays[].observed` may change.
   Record any exclusions instead of deleting entries. Predeclare exclusion
   rules in panel metadata where possible and retain deviations and reasons.
3. Integrity and schema errors stop analysis before output. The CSV contains
   one row per assay with nested JSON for band events and digest lanes. The
   Markdown lists exclusions, failures and discrepancies as well as rates.

The primer SHA-256 covers UTF-8 `forward|reverse`. Each `prediction_sha256`
covers a JSON array of the panel header (all non-assay fields plus sorted
`assay_ids`) and the complete assay except `observed` and the prediction
hash itself. Python JSON encoding uses sorted keys, compact separators, UTF-8
without ASCII escaping and no non-finite numbers. List order and numeric
representations matter. Changes to prediction, raw evidence, protocol,
identity, strata, model or membership invalidate the corresponding checks.
These checks detect edits relative to stored hashes. They cannot authenticate
an author or establish timing if someone replaces the entire snapshot.

### Required schema 1.1 fields

- `schema_version` = `"1.1"`, `panel_version`, `assays`, and
  `matching` = `{"method":"visible-log-gap-v1","min_log10_gap":0.04}`.
- `provenance` includes `package_version`, `git_revision` (use
  `"unavailable"` if unknown), `reference_id` (database identity or
  fingerprint), nonempty `specificity_parameters` and `model_versions`
  for specificity, gel, risk and restriction. Record the prediction run's
  versions, not those of a subsequent analysis environment. Retain additional
  per-assay raw evidence in `prediction` independently of aggregate scores.
- Each assay has unique `assay_id`, `category`, optional `variant_class`
  (default unknown), `primers.forward`, `primers.reverse` and a `prediction`
  containing `expected_band_sizes`, `expected_off_target_sizes`, `specific`
  (boolean or null), `search_completeness`, `rank` (A/B/C/D/I),
  `risk_score` and `risk_level` (low/medium/high). The size lists contain
  one positive integer bp value per predicted product, including duplicates.
- `protocol` records `replicates_planned`, `annealing_temperature_c`,
  `magnesium_mm`, `cycles`, `gel_percent`, `ladder`, and `min_visible_bp`.
- `observed.status` defaults to `pending`. `excluded` requires a nonblank
  `exclusion_reason`. Both are outside outcome denominators. Assessed statuses
  are `confirmed` (intended pattern without extras), `weak_amplification`,
  `failed_amplification` (empty sizes), `extra_bands` and `unexpected_sizes`.
  Assessment requires `replicates_completed` ≥ 2, `replicate_agreement` true,
  and consistent undigested `band_count` and `band_sizes`. Unresolved
  disagreements stay pending. Independent status labels are retained even
  when measured sizes disagree with predictions.
- For CAPS and dCAPS, `prediction.caps` contains `enzyme`, `fragments_a`,
  `fragments_b` and `background_sizes` (predicted post-digest background,
  explicitly empty when none). `observed.digest_bands` maps independently
  labeled AA, AB or BB lanes to measured sizes. Missing keys mean unavailable
  lanes. Empty arrays mean observed lanes with no bands. A manual
  `caps_concordant` flag cannot substitute for fragment measurements.

## Visible-band comparison and denominators

`visible-log-gap-v1` uses the [gel model](../primerblast_oss/gel.py)
criterion |log10(a) − log10(b)| < 0.04 for co-migration and size matches.
This is a fixed compatibility rule, without an inferred adjustment from
ladder or gel percentage. Predicted sizes below the recorded visibility
limit are listed separately. Observations below that declared limit require
metadata review. Adjacent compatible predicted sizes form one event by
transitive grouping. Origin and multiplicity remain in the CSV. Each observed
size in ascending order goes to the first unused event with any compatible
member. A match to multiple candidates or competition for an already matched
event flags ambiguous assignment.

- **Assays.** Amplification failure uses all assessed assays predicting an
  intended product. Single-band rate further requires `specific=true`.
  Confirmation rates by rank, risk, locus and variant class use the recorded
  `confirmed` status within that intended-product cohort. They are descriptive
  fractions, not predictions of future success.
- **Attribution.** Ambiguous assignment is reported over assessed assays.
  Such rows are omitted from recovery, extra, clean and event fractions.
  Extra-band rate counts assays with any observed band outside intended
  events. Recovery requires all visible intended events matched. A clean
  pattern also requires zero extras. Both require a visible intended event.
  A mixed intended/background event can look clean without identifying
  either product.
- **Events.** Off-band recall and unobserved fraction divide matched and
  missing background-only events by predicted visible background-only
  events. Explained and unmatched fractions divide matches and unmatched
  observations by observed extras. A predicted 800 bp event and an unrelated
  observed 250 bp extra give one miss and one unmatched extra. There is no
  event-level false-positive rate without defined true negatives. Visibility
  and size agreement cannot establish sequence identity or product absence.
- **Assay-level detection of visible extra bands.** Each eligible undigested
  assay contributes once. A positive prediction requires at least one visible
  background-only event. A positive observation requires at least one extra
  band, including unmatched bands. The assay-level sensitivity is TP/(TP+FN)
  among observed extra patterns. The false-positive rate is FP/(FP+TN)
  among observed patterns with no extra. For example, an 800 bp prediction
  and a 250 bp extra count as a positive pair for presence alone, while the
  event comparison above still records a miss and an unmatched observation.
  These outcomes cannot identify the amplified sequence or measure
  biological off-target specificity.
  - Require a complete search, a non-null specificity call, rank other than
    I, and an assessment with status `confirmed`, `extra_bands` or
    `unexpected_sizes`. Exclude weak amplification conservatively because
    faint products can be missed. Pending, excluded and failed assays
    also stay outside both denominators.
  - Require at least one intended event, all intended products above or at
    the visibility limit, all intended events recovered, unambiguous
    assignment and no mixed intended/background event. A hidden background
    product alone cannot predict a visible extra. The existing scoreability
    flag would discard unmatched observations, so it is not used here.
  - CSV fields `visible_extra_call` (TP/FN/FP/TN) and
    `visible_extra_omission` (first unmet condition) document membership.
    Both rates are conditional on this selected cohort and may differ from
    rates in broader panels.
- **Gel scoreability.** Among assessed assays with a visible intended event,
  require all intended products visible and matched, no mixed event, no
  ambiguous assignment and no unmatched observation. Matched separate
  background bands are permitted. This describes undigested patterns only.
- **Digest lanes.** AA uses A fragments, BB uses B, AB uses both. Include
  the same digest background in each. Among observed lanes with visible
  intended fragments, concordance requires complete one-to-one agreement
  of visible events without ambiguity or extras. Scoreability additionally
  requires AA/AB/BB distinguishability using the existing
  `genotype_pattern_discrimination` on visible fragments with background.

Every cell shows numerator and denominator. Empty cells read `n/a`.
Wilson 95% intervals are nominal and can understate uncertainty for
correlated bands, lanes or assays. Independent outcomes and a held-out or
fresh evaluation set are still needed before any threshold refit can be
validated. Keep exploratory changes and historical model versions separate.
