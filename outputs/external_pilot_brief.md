# Pilot collaboration brief

## Research question

Can a fixed, auditable mutation-window ranking model improve experimental candidate selection or
reduce review effort compared with a collaborating lab's existing process? The software is research-only.
Current NCI results are retrospective and exploratory, with an outcome-schema amendment and poor
probability transfer. They do not establish clinical benefit or external validation.

## Proposed partner and data

One cancer-immunology group with an immunologist, bioinformatician and independent data custodian.
The initial cohort should use mutation-window CD8-recognition experiments compatible with development,
with de-identified patient/record IDs, sequence and mutation/transcript context, expression and exome VAF
deciles with documented methods, RNA mutation-detection status, and experimental positives, negatives
and explicitly unknown outcomes. Complete screened cohorts are preferable; prespecified partial-outcome
handling is supported. Licensing, consent and institutional data controls must permit the intended analysis.

## Evaluation agreement before outcome access

The custodian retains outcomes while the team reviews feature/assay compatibility, patient aliases,
source and sequence overlap, missingness and source/predictor provenance. Agree on the patient and
response counts needed, testing budget, comparator, primary metric, meaningful improvement and failure
criteria with appropriate statistical input. Fix all model coefficients, transforms, calibration and
protocol choices before releasing outcomes. No retraining or selecting favorable test subsets is allowed.

The implemented runner freezes predictions, joins the complete candidate/outcome roster, preserves
unknown labels, and reports ranking, calibration, coverage, baseline comparisons and patient-cluster
uncertainty. Scientific equivalence and independence need human verification. Local hashes are not
independent blinding attestations. Existing baseline measurements are supported; a custom lab-workflow
comparator or analyst-time study requires an agreed additional adapter and measurement process.

## Measures of usefulness

Scientific usefulness means more experimentally positive candidates at a fixed testing budget, with
uncertainty and missed responses reported. Operational usefulness means measured changes in review
time and evidence completeness, assessed separately from biological performance. A favorable AUROC
alone is not sufficient. Decide the next model-development or independent-confirmation step from the
full result, including negative findings.

## Suggested initial message

We are developing a research-only, auditable tool for prioritizing mutation-containing cancer antigen
candidates. Would your group consider a fixed-model evaluation on a compatible, de-identified cohort,
with experimental outcomes retained by your data custodian until predictions are locked? We would
agree on overlap checks, assay compatibility, missing outcomes and comparison criteria before access.
The goal is to measure experimental selection value and review effort, not make treatment recommendations.

This is an unsent draft. No collaborator has been contacted or agreed to participate, and no new patient
cohort has been obtained. The supplied demonstration uses synthetic data only.
