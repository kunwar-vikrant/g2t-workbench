# Genome-to-Therapy Workbench 0.2: verification and experimental evaluation

Date: 2026-10-16. This release strengthens software integrity and provides a measured experimental baseline.
Clinical readiness, manufacturing suitability, patient benefit, and safety remain unestablished.

## What changed

- Strict JSON types reject text booleans, numeric strings, NaN/infinity, duplicate keys, unsupported fields,
  duplicate HLA entries, malformed peptides, and inconsistent source rows.
- Unknown normalized feature values remain `null`. The importer no longer invents variant confidence,
  cancer-cell fraction, clone prevalence, safety, essentiality, manufacturing feasibility, or uncertainty.
- Binding and presentation have separate fields. Allele-specific thresholds are used only when the source
  run actually enabled them. Binding, presentation, and immunogenicity use their respective source thresholds.
- Numeric scores alone cannot establish review eligibility. Required case and candidate evidence must match
  local, content-addressed JSON artifacts by subject, feature, value, kind, method, source, and version.
  Synthetic evidence, absent peptides, declared missing evidence, missing values, unsupported safety kinds,
  and absent uncertainty calibration references block eligibility.
- Frozen prediction files preserve the model fingerprint, source and feature digests, policy, and prediction
  rows. Evaluation rejects mismatched sources, modified predictions, changed model code, duplicate labels,
  incomplete joins, and mismatched peptides. Patient identity and methodological independence still require audit.
- The interface shows review eligibility, candidate evidence coverage, explicit exclusions, and research
  priority scores. It includes a public HCC1395 loader and handles narrow screens.

Artifact checking verifies content integrity and claim matching. It does not authenticate a laboratory,
prove an assay result, or validate the scientific quality of a review or calibration reference.

## Original TESLA experimental benchmark

The original Wells et al. Table S4 contains 608 assay records from six patients and 37 positive T-cell
recognition results. Source: [Wells et al., Cell (2020)](https://pubmed.ncbi.nlm.nih.gov/33038342/),
[original Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420311569-mmc4.xlsx).

The downloaded original source checksum is:

`5cd384753464e981712af15dffa3b8cb5a3c2c5026e8cd80894a17f9df6236fe`

Feature extraction used only patient ID, HLA, peptide, published NetMHCpan binding prediction, and tumor
abundance. `VALIDATED`, measured binding affinity, assay measurements, number of predicting teams, and
other post-assay information were excluded from the prediction inputs.

The fixed transforms were `500 / (500 + predicted binding affinity)` and
`tumor abundance / (tumor abundance + 2.5)`. All other numeric workbench features remained null. Abundance
was missing in 204 rows and was not filled. No gene, genome build, matched sample confirmation, cell-surface
presentation result, or clinical eligibility was invented from this assay table. The evaluation uses a
dedicated incomplete-assay path, rather than representing the table as complete patient case payloads.

The first prediction snapshot was written before joining assay labels. Later input-validation-only
changes required new software fingerprints; the release snapshot's 608 prediction records were confirmed
identical to the first snapshot. No ranking weights or normalization parameters were changed in response
to the TESLA outcome results. This is exploratory retrospective evaluation without preregistration or an
independent assessor. It is not a confirmatory independent validation study.

| Metric | Workbench partial-feature score | Published binding prediction alone |
|---|---:|---:|
| AUROC | 0.721943 | 0.747314 |
| Average precision | 0.190737 | 0.149660 |
| Positive prevalence | 0.060855 | 0.060855 |
| Precision at 10 per patient | 21.7% | 16.7% |
| Positive assay records in 60 selected rows | 13 | 10 |
| Mean patient recall at 10 | 36.7% | 33.1% |

The workbench has lower AUROC and higher average precision/top-10 precision in this sample. No statistical
superiority is established. These are assay-record rankings within the study's preselected candidates,
not treatment success rates or sensitivity across all possible tumor neoantigens.

Patient-cluster bootstrap percentile intervals used 500 replicates and a fixed seed:

| Workbench metric | Approximate 95% interval |
|---|---:|
| AUROC | 0.618941–0.803027 |
| Average precision | 0.087931–0.343200 |
| Mean patient recall at 10 | 0.198718–0.550926 |
| Precision at 10 per patient | 0.100000–0.350000 |

Six patients provide limited evidence for generalization. The intervals are descriptive and unstable for
small cohorts. HLA subgroup summaries are available in the JSON, with overlapping groups and small counts.
There are three repeated patient/peptide/HLA assay rows. They were retained as distinct source assay records
and resampled together with their patient. Untested candidates were not assigned negative labels.

The AUROC and average-precision values were independently recalculated with NumPy pairwise comparisons
and pandas grouped cumulative counts and agreed with the evaluator. Expression-only and presentation-only
comparators are marked unavailable for a complete-panel comparison when their source coverage is incomplete.

## HCC1395 development concordance

The pinned official pVACtools aggregate contains 359 records and 11 computational Pass labels. Source:
[pVACtools](https://github.com/griffithlab/pVACtools), commit
`c76ea9d26d549d479affe9ce31f551295fadcde7`.

| Check | Version 0.2 result |
|---|---:|
| Imported records | 359 |
| AUROC against pVACtools Pass versus other tiers | 0.986416 |
| Pass records in the top 11 | 8 of 11 |
| Review-eligible candidates | 0 |
| Records with missing safety and uncertainty values | 359 |

The high agreement is expected to share information with pVACtools' computational rules. The tier and
passing-peptide counts are excluded from numerical inputs. This fixture was inspected during development
and cannot establish independent predictive accuracy. Blocking every record verifies this missing-evidence
path, rather than sensitivity for detecting biologically unsafe targets.

## Software checks

All 35 automated tests passed, including HTTP integration tests. The suite exercises malformed and coerced
types, non-finite values, duplicate keys and identifiers, duplicate HLA entries, peptide absence, explicit
missing values, missing artifacts, altered artifact contents, wrong subjects and feature values, synthetic
evidence, unsupported safety kinds, missing calibration references, altered prediction snapshots, exact
outcome matching, baseline metric arithmetic, and the fully supported artificial positive-control path.

The schema and both the synthetic example and 359-record public payload were independently validated with
`jsonschema 4.26.0`. JavaScript syntax checking passed. The interface was checked in the local browser.
The unit-test artifacts are artificial test fixtures and do not constitute biological validation.

## Reproduce the TESLA evaluation

Use Python with pandas installed for spreadsheet extraction; the app and core evaluator use only the
standard library. Run from the project directory and choose new output filenames, because snapshots and
study reports refuse to overwrite existing files:

```bash
PYTHONPATH=src python scripts/tesla_validation.py prepare \
  work/validation/TESLA_TableS4.xlsx \
  --expected-sha256 5cd384753464e981712af15dffa3b8cb5a3c2c5026e8cd80894a17f9df6236fe \
  --output work/tesla_frozen.json

PYTHONPATH=src python scripts/tesla_validation.py evaluate \
  work/validation/TESLA_TableS4.xlsx \
  --frozen work/tesla_frozen.json --output work/tesla_evaluation.json
```

Saved results: `tesla_v02_release_frozen.json`, `tesla_v02_release_evaluation.json`,
`hcc1395_v02_case.json`, and `hcc1395_v02_benchmark.json`. The report and snapshots retain source digests.
The version 0.1 report and outputs are historical and must not be used with the version 0.2 schema.

## Remaining work before biological or clinical deployment

The implemented scorer remains a manually weighted baseline. Further predictive development needs a
separate, curated training/development collection and an untouched external evaluation cohort. That
collection must capture assay context, patient identity, tissue, predictor provenance, and training-data
overlap. Evaluation should use registered endpoints and compare against binding/presentation baselines.

The sequencing workflow itself still requires an implemented, validated raw-read pipeline, laboratory QC,
reference/version management, and independent variant/HLA checks. Normal-tissue expression, homologous
self peptides, clonality, escape mechanisms, manufacturability, calibrated uncertainty, institutional
security, and authorized review are still required for the intended downstream use. Prospective studies
and appropriate clinical/regulatory oversight are necessary to establish safety and patient benefit.

The software can now expose and enforce evidence gaps and support reproducible experimental evaluation.
It cannot yet establish that a proposed personalized medicine is effective or safe.
