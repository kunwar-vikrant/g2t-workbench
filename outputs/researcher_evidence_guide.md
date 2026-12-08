# Researcher evidence contract (0.2)

The pipeline preserves measurements, predictions, unknown values, and review provenance. A priority score
is a deterministic ranking value. It is not a response probability, a toxicity estimate, or a clinical release.

## Case and candidate inputs

Use `schemas/case.schema.json`. Supply literal JSON `true`/`false` values, finite numbers, and explicit
`null` for unknown feature values. Numeric strings and coercible flags are rejected. Case metadata includes
the exact genome build, pseudonymous case ID, consent reference, matched-normal and RNA confirmations,
and high-resolution HLA alleles. HLA validation checks syntax and supported classical loci; it does not
query an authoritative allele registry or infer class-II heterodimers.

The normalized numeric fields are method-specific inputs. For each transformation, record its units,
normalization, tool/model version, reference data, source digest, and calibration evidence where applicable.
Values in [0,1] are not automatically probabilities. Unknown evidence must remain unknown.

HLA binding and cell-surface presentation have separate inputs (`mhc1_binding`, `mhc2_binding`,
`mhc1_presentation`, `mhc2_presentation`). Binding must not be relabeled as observed presentation. Only the
class or classes supported by a candidate's HLA alleles require corresponding class-specific features.

The pVACseq adapter consumes source measurements and predictions. It does not infer cancer-cell fraction,
clone identity, safety, essentiality, manufacturing feasibility, or calibrated uncertainty. These stay null
unless an upstream workflow supplies them through a separately documented and reviewed mapping. pVACseq
tiers, passing-peptide counts, and mutant/wildtype percentile differences do not become safety evidence.

## Eligibility for research review

Every research candidate needs a valid peptide, all values required by the policy, and matching artifacts
for the peptide and those values. Case artifacts are also required for `matched_normal`, `tumor_rna`,
`genome_build`, `hla_alleles`, and `consent_code`. Annotations declaring missing evidence block eligibility,
even when favorable numeric values were supplied. Synthetic cases and synthetic artifacts stay excluded.

Configure the operator-controlled artifact directory at startup:

```bash
PYTHONPATH=src python3 -m g2t serve --evidence-dir /absolute/path/to/reviewed-artifacts
```

The default host is local loopback. The prototype has no institutional authentication, encrypted storage,
or clinical release controls. Network binding and production hosting need a separate security implementation.

Each feature's `evidence` entry contains:

```json
{
  "kind": "review",
  "source": "institutional report reference",
  "method": "documented assessment method",
  "version": "method-version",
  "artifact_sha256": "<64-character lowercase SHA-256 digest>",
  "calibration_id": ""
}
```

Supported kinds are `prediction`, `measurement`, `review`, and `synthetic`. Normal-tissue safety and
self-similarity require measurement or review records. Uncertainty requires a nonempty calibration
reference that also appears in the matched claim; the software does not itself validate that calibration study.

Artifacts are UTF-8 JSON named `<digest>.json`, where the digest is computed from the exact file bytes.
They contain a `claims` array. Each matching claim binds:

```json
{
  "case_id": "CASE-001",
  "candidate_id": "CANDIDATE-001",
  "feature": "rna_expression",
  "value": 0.8,
  "kind": "measurement",
  "source": "institutional report reference",
  "method": "documented assessment method",
  "version": "method-version",
  "calibration_id": ""
}
```

Use `candidate_id: null` for case claims. Case HLA values are arrays. Numeric candidate feature claims use
the parsed float representation, such as `1.0`. A report can contain multiple claims. Additional report
content can document raw measurements, units, source files, QC, reviewers, and interpretation.

Verification checks the digest, file boundary, exact case/candidate/feature/value, evidence kind, source,
method, version, and calibration reference. Symbolic-link files are rejected. Artifacts are limited to
1 MiB each and 64 unique artifacts per analysis; larger studies should group claims in reviewed reports.
The cache lasts for one analysis and never carries approval across requests.

These checks establish content integrity and claim matching. They do not authenticate a laboratory,
establish a reviewer's authority, independently confirm a biological claim, or establish clinical safety.
An institution must control report production, authenticate reviewers, review underlying assays and methods,
and enforce the clinical governance required for its intended use.

## Experimental evaluation

Separate outcome labels from features. Use `freeze-cohort` for full case payloads or `freeze-assay` for
incomplete published assay panels. Both store the policy, scoring-code fingerprint, feature digests, and
predictions before outcome evaluation. The assay-panel path never invents genome builds or sample confirmations.

An outcome document contains `dataset_id`, `source`, `assay_method`, `artifact_sha256`, an `endpoint` of
`t_cell_response` or `peptide_presentation`, and a `records` array:

```json
{
  "case_id": "CASE-001",
  "candidate_id": "CANDIDATE-001",
  "peptide": "<exact source peptide>",
  "label": true
}
```

Provide the original assay file to `evaluate-outcomes --assay-artifact`. Every frozen candidate must have
exactly one outcome record with the same peptide. Untested candidates must not be assigned negative labels;
define the assayed panel in advance. A subset requires a separately declared protocol and snapshot.

The evaluator reports AUROC, tie-aware average precision, precision and recall at a fixed per-patient budget,
patient-level summaries, HLA subgroup metrics, and 500 patient-cluster bootstrap replicates by default.
Expression, binding, and presentation baselines report coverage and receive complete-panel comparison only
when all rows have the baseline value. Uncalibrated scores receive no Brier score or probability calibration claim.

The dataset must be audited for patient identity, peptide and upstream predictor-training overlap with
development data. Hashes do not prevent a local operator from creating a new snapshot after inspecting labels.
Formal validation needs registration, external oversight, larger independent cohorts, and endpoint-specific
acceptance criteria. A strong ranking benchmark alone cannot establish medicine safety or patient benefit.
