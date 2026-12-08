# External cohort runner guide

The external runner applies the saved NCI mutation-window model to a new research cohort without
retraining, retuning, recalibrating or fitting preprocessing on the new data. It produces a readable
HTML report and an auditable JSON result. It does not choose a treatment or establish clinical validity.

## Try the completed software rehearsal

Open [the synthetic rehearsal report](external_software_rehearsal/report.html). It demonstrates the
report layout using 32 artificial candidates from four artificial subjects, with four intentionally
unknown outcomes. Its scores and artificial labels provide no evidence of biological accuracy.

The rehearsal copied the existing registry into its own directory, preserving historical inspection
status and reference data. The real trained model, original registry and previous NCI results were
unchanged. [Integrity checks](external_software_rehearsal/integrity_checks.json) record that check.
The full regression suite passed 63 tests, including localhost API tests, with no skips in the modeling
environment. [Verification results](external_runner_verification.json) also confirm unchanged original
predictions and agreement with independent numerical checks.

To repeat the rehearsal, run this from the project directory using a new destination:

```bash
PYTHONPATH=src work/modeling-venv/bin/python scripts/external_rehearsal.py \
  --root outputs/external_rehearsal_new
```

The command refuses an existing destination. It does not contact a research partner or use new patient
data. Browser preview automation could not open the local HTML file because its security policy blocks
file URLs; the report content, escaping and generated values were checked programmatically, not visually.

## Prepare a genuine new cohort

A researcher and data custodian should prepare a de-identified feature export and keep experimental
outcomes separately. Use a compatible mutation-window CD8-recognition endpoint. Short peptide/HLA
assays, binding-only experiments and vaccine-response outcomes are not interchangeable with this model's
development endpoint.

The feature export uses the existing research dataset contract. Each row needs a stable record ID,
pseudonymous subject ID, canonical mutation-window sequence, source row, mutation/transcript assay
context, HLA allele or null, all supported raw feature keys, and `label: null`. Source version, license,
HTTPS provenance reference, exact SHA-256, feature methods and unresolved predictor-training overlap
must be documented. The provenance URL is metadata; the runner does not upload or retrieve the source.

The current saved model uses expression decile, exome VAF decile, RNA variant-detection flag, sequence
length and hydrophobic fraction. Missing values remain null; never replace them with plausible-looking
numbers. A curator must explain compatible units and calculation methods. Matching field names or
numeric ranges does not establish scientific compatibility, especially for sample-relative deciles.

[The rehearsal feature file](external_software_rehearsal/cohort_features.json) shows the JSON structure
only. Its metadata and measurements explicitly describe artificial data and must not be relabeled as a
real cohort. The original feature artifact, not the normalized JSON itself, supplies the source checksum.
Genomic and linked clinical data need appropriate consent, access controls and institutional oversight;
pseudonymous IDs alone do not establish permission or privacy protection.

## Register and audit before opening outcomes

The following commands use placeholders for files supplied by the partner. `LAB_COHORT_ID` must equal
the dataset ID inside the curated feature JSON. Run commands from the project directory:

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/research-registry register lab_features.json \
  --source original_feature_export.json --role sealed_test

PYTHONPATH=src work/modeling-venv/bin/python -m g2t external \
  --registry work/research-registry --output outputs/lab_audit.json \
  audit nci-window-model-01 LAB_COHORT_ID --protocol lab_protocol.json
```

Adapt [the example protocol structure](external_software_rehearsal/protocol.json) with the curator.
For a real study set `purpose` to `external_research`; supply real feature-equivalence explanations,
assay-equivalence justification and an identity review. `aliases` maps `namespace:subject` keys to
one-step canonical identities. Patient aliases outside those declarations cannot be automatically ruled out.

Choose `missing_outcomes: "forbid"` for a fully assayed cohort, or `"screened_only"` to prespecify that
unknown outcomes remain null and assessed-subset metrics are reported separately. Set the per-feature
missing-data ceiling, top-k budget, bootstrap count and seed before locking. The primary metric is fixed
to average precision. Agree independently on the sample-size rationale, scientifically meaningful
improvement and any multiplicity handling; the software does not decide scientific success.

The audit checks all original development/test sources and registered labeled or revealed cohorts.
Known source, study, patient, exact-sequence, single-substitution/indel, I/L-equivalent or cross-unit
containment overlap blocks locking. It never removes new test rows to improve the result. Duplicate
assay units and excess missing model features must be resolved before locking. Whole-window checks
can miss shared embedded epitopes, so the audit is not proof of independence.

## Lock and freeze the unchanged model

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t external \
  --registry work/research-registry --output outputs/lab_locked_protocol.json \
  lock nci-window-model-01 LAB_COHORT_ID lab-external-plan --protocol lab_protocol.json

PYTHONPATH=src work/modeling-venv/bin/python -m g2t external \
  --registry work/research-registry --output outputs/lab_frozen_predictions.json \
  freeze lab-external-plan lab-external-run
```

Only one external protocol can be locked per feature-source artifact through this runner. Review the
audit before committing. Changes to model, analytical code, cohort or inspected-reference inventory
invalidate the lock. The original `src/g2t/research` package is untouched, so historical fingerprints stay
valid. The new package has its own fingerprint. Keep the complete provenance registry and source
snapshots; a standalone model JSON is not sufficient for these checks.

## Join outcomes once and read the report

The custodian supplies a separate JSON object containing the exact cohort `dataset_id`, `unit`,
`endpoint`, `assay_method` and `records`. Every original candidate must occur exactly once. Each outcome
record contains exactly `record_id`, `subject_id`, `peptide`, `hla_allele`, `assay_context` and `label`.
Labels are literal `true`/`false`, or null only if screened-only handling was locked beforehand.
Metadata and all identity fields must match the frozen feature dataset.

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t external \
  --registry work/research-registry --output outputs/lab_evaluation.json \
  --html outputs/lab_report.html evaluate lab-external-run --outcomes lab_outcomes.json
```

The outcome artifact is snapshotted and its receipt committed before JSON parsing. The cohort becomes
inspected even if parsing, identity matching or calculation fails. The reveal digest commits the artifact
receipt; the successful report additionally records the parsed-outcome digest. Failure records are saved
as `RUN_ID-failure`. Repeating an evaluation or renaming an inspected source cannot restore holdout status.
Correcting a failed outcome export requires an explicitly retrospective reanalysis process, not another
claim of untouched evaluation through this workflow.

Exports never overwrite existing files. Recover a registered report without opening outcomes again:

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t external \
  --registry work/research-registry --output outputs/lab_recovered_evaluation.json \
  --html outputs/lab_recovered_report.html show lab-external-run-evaluation
```

Read outcome coverage first, then assayed-only ranking and calibration. Full-cohort top-k bounds keep
unknown outcomes unknown. Expression, binding and presentation comparisons are available only where
their raw measurements exist; paired model/baseline metrics use identical rows. Patient-cluster intervals
are exploratory and may be unstable with few patients or responses. No universal probability cutoff is
validated, and model output is not a probability of cure or vaccine benefit.

The browser workbench still uses its older scoring path. This command-line runner does not wire the
learned model into clinical eligibility. A partner's custom workflow baseline and review-time measurements
still need a separate agreed adapter and pilot design. Local registry hashes cannot establish independent
blinding or protect against an administrator replacing the entire registry.
