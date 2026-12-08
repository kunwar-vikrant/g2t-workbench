# Genome-to-Therapy Workbench

An auditable, research-use-only prototype for prioritizing personalized cancer neoantigen candidates.
The MVP validates a pseudonymized case payload, applies explicit safety and evidence gates, scores each
candidate, constructs a portfolio that rewards HLA and tumor-clone coverage, and exposes the full decision
trace through a local API and researcher UI.

> **Not for clinical use.** This software does not diagnose disease, recommend treatment, generate a
> manufacturable medicine, or establish safety or efficacy. The bundled example is synthetic; the optional
> validation adapter can consume public reference outputs that must be obtained from their original source.

Start with the [reproduction guide and results index](docs/REPRODUCE.md) for a clean-checkout
test, the synthetic lab handoff, recorded human and canine findings, and instructions for obtaining
the inputs needed for historical experiments.

## Research model development

The separate `g2t research` command now provides a source-verified dataset registry, patient/sequence
overlap audits, patient-grouped logistic-model training, separate-patient calibration, immutable JSON
weights, and prediction freezing before outcome evaluation. The browser's v0.2 score is unchanged.

The NCI public-data run produced exploratory screened-only AUROC `0.849911` and average precision
`0.056809`, versus expression-only `0.816829` and `0.033872`. The test source contains 5,014 unscreened
rows, which were never assigned negative labels. A documented post-freeze outcome-schema amendment
was required, so this is not fully prespecified confirmation. Calibration overpredicts observed responses.
These mutation-window results do not validate vaccine peptide selection or treatment effectiveness.

See [research usage](docs/RESEARCH_WORKFLOW.md), [the NCI validation report](outputs/nci_research_report.md),
and [numerical and regression checks](outputs/research_verification_checks.json). Training uses optional
dependencies pinned in `scripts/requirements-research.txt`; the original app remains dependency-free.

## Fixed model external cohort runner

`g2t external` now applies the saved model to a separately registered cohort without retraining.
It audits source/study/patient/sequence overlap, locks feature and assay equivalence declarations and
missing-outcome handling, freezes predictions, and evaluates separately supplied outcomes. Original
research model/code fingerprints and the browser's v0.2 scoring remain unchanged.

Start with the [external runner guide](outputs/external_runner_guide.md) and the
[synthetic rehearsal report](outputs/external_software_rehearsal/report.html). The rehearsal uses artificial
records and outcomes, not an external biological validation. A [pilot collaboration brief](outputs/external_pilot_brief.md)
describes the real cohort and partner input still needed. No outreach has been sent.

## Run it

The app uses the Python 3.11+ standard library. The full test suite also exercises the optional
research dependencies. See the reproduction guide for the pinned test environment.

```bash
make test
make demo
make serve
```

Open `http://127.0.0.1:8787`, load the synthetic case, and analyze it.

The command-line interface can also produce an auditable JSON result:

```bash
PYTHONPATH=src python3 -m g2t analyze examples/demo_case.json \
  --max-candidates 10 --output outputs/demo_result.json
```

## Validation in version 0.2

The workbench is an uncalibrated deterministic research baseline. The original TESLA Table S4 provides
608 assay records across six patients, including 37 positive T-cell recognition results. Predictions were
frozen before joining assay labels. On the available binding and abundance features, AUROC was `0.721943`
(patient-cluster bootstrap 95% interval `0.618941–0.803027`), average precision was `0.190737`, and the top
10 per patient contained 13 positive assay records out of 60. Binding alone had a higher AUROC (`0.747314`)
and lower top-10 precision (`16.7%` versus `21.7%`). This is retrospective exploratory evaluation with a
small, preselected cohort. It does not establish clinical readiness or superiority over the baseline.

The HCC1395 fixture is a **development concordance check** because it was inspected during adapter
development. In version 0.2, AUROC against its computational Pass tiers is `0.986416`, with `8/11` Pass
calls in the top 11. These figures are not biological accuracy. All 359 candidates remain excluded from
review eligibility because required feature values and supporting artifacts are missing.

The app rejects text booleans, numeric strings, non-finite values, duplicate JSON keys, unsupported fields,
and malformed peptides. Unknown measurements must be explicitly `null`. Review eligibility requires a
peptide, all policy-required values, and matching local evidence artifacts for case and candidate claims.
The synthetic demonstration always stays excluded. Artifact integrity does not establish scientific validity.

See [the version 0.2 validation report](outputs/research_validation_v02.md) and
[the researcher evidence contract](docs/EVIDENCE_CONTRACT.md).

To repeat the public-reference import after obtaining the two pinned pVACtools files:

```bash
PYTHONPATH=src python3 -m g2t import-pvacseq \
  HCC1395_TUMOR_DNA.Combined.all_epitopes.aggregated.tsv \
  HCC1395_TUMOR_DNA.Combined.all_epitopes.aggregated.metrics.json \
  --output outputs/hcc1395_v02_case.json

PYTHONPATH=src python3 -m g2t benchmark-pvacseq \
  outputs/hcc1395_v02_case.json \
  --output outputs/hcc1395_v02_benchmark.json
```

The **Load HCC1395** button reads that imported public payload. Other datasets require `--manifest`
pointing to explicit case metadata. The importer never infers consent, sample pairing, or a genome build
from a filename. Old version 0.1 payloads need the additional binding fields and explicit missing values.

For a complete case cohort, lock predictions and then join separately supplied assay outcomes:

```bash
PYTHONPATH=src python3 -m g2t freeze-cohort case1.json case2.json \
  --development-case-ids examples/development_case_ids.json --top-k 10 \
  --output work/frozen_cohort.json

PYTHONPATH=src python3 -m g2t evaluate-outcomes work/frozen_cohort.json outcomes.json \
  --assay-artifact original_assay_file.xlsx --output work/evaluation.json
```

`freeze-assay` supports incomplete published assay panels without inventing sample metadata. The TESLA
reproduction adapter is `scripts/tesla_validation.py`; it needs pandas for read-only extraction. The app
and core evaluators still require only the Python standard library. Frozen files cannot be overwritten
through the freeze commands, and evaluation rejects modified model code, predictions, unmatched rows,
duplicate outcomes, and mismatched peptides or source checksums. Integrity hashes cannot prove that a
study was registered in advance; independence still needs an external audit.

The optional analysis dependencies used for the recorded study run are pinned in
`scripts/requirements-validation.txt`. They can be installed in a separate virtual environment.

## API

`POST /api/analyze` accepts the payload described by `schemas/case.schema.json`.

```bash
curl -X POST http://127.0.0.1:8787/api/analyze \
  -H 'Content-Type: application/json' \
  --data-binary @examples/demo_case.json
```

Other endpoints:

- `GET /api/health`
- `GET /api/schema`
- `GET /examples/demo_case.json`
- `GET /examples/hcc1395_reference.json` (after importing the public fixture)

## What is implemented

- Required tumor/matched-normal DNA, tumor RNA, consent, and HLA evidence checks.
- Strict JSON types, explicit missing values, local artifact verification, and separate HLA binding/presentation inputs.
- Range, identifier, duplicate, event-type, and HLA-consistency validation.
- Transparent component scores for molecular evidence, antigen presentation, tumor coverage, biological
  value, safety, and translational feasibility.
- Hard evidence/safety gates that aggregate ranking cannot override.
- Explicit penalties for uncertainty, tumor escape, and self-similarity risk.
- Greedy portfolio construction with HLA, clone, and event-type diversity plus gene-redundancy penalties.
- SHA-256 input digest, model policy, software version, runtime version, and timestamp provenance.
- Standard-library local API and responsive review interface.
- Synthetic example, JSON schemas, container definition, and automated tests.
- A pVACseq aggregate adapter and label-isolated benchmark for a public tumor-normal reference fixture.
- Frozen prediction snapshots, exact experimental-outcome joins, average precision, per-patient top-k metrics,
  HLA subgroup summaries, baselines, and patient-cluster bootstrap intervals.

## What comes next

1. Build version-pinned adapters for institutional GATK/pVACtools/HLA/RNA/clonality workflows.
2. Integrate institutional artifact authentication, scientifically reviewed feature mappings, and uncertainty calibration.
3. Import GA4GH VRS variants, Phenopackets, and HL7 FHIR Genomics reports.
4. Add role-based access, encrypted persistence, audit events, and institution identity integration.
5. Register a retrospective validation protocol and curate training data distinct from untouched evaluation cohorts.
6. Add external and prospective silent validation before any interventional use.

See [the architecture and validation plan](docs/ARCHITECTURE.md) and
[the sequencing integration contract](workflow/README.md).

## Design choices

The first release begins after variant calling. Raw genomics workflows require large reference bundles,
specialized tools, institutional compute, and site-specific validation. Keeping that boundary explicit
prevents a lightweight prototype from being mistaken for a validated sequencing pipeline.

The current score is deterministic and explainable. It establishes the data contract, review UX, safety
gates, and evaluation harness needed before training models on appropriately consented experimental and
clinical outcomes.

## License

Apache-2.0. A formal license file should be added before public distribution.
