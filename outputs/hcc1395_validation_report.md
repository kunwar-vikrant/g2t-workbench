# HCC1395 public-reference verification report

> Historical version 0.1 report. Superseded by [the version 0.2 report](research_validation_v02.md).
> These results used placeholder confidence and safety values, VAF-based clonality estimates, and eligibility
> checks that did not enforce supporting artifacts. The fixture was inspected while revising the adapter,
> so these figures describe development concordance. They do not independently validate biological accuracy
> or robust detection of unsafe targets. Version 0.2 removes those assumptions and closes the identified gaps.

Run date: 2026-09-15

System: Genome-to-Therapy Workbench research prototype

Status: software verification only; not clinical validation

## Outcome

The workbench successfully imported and evaluated 359 real candidate records from the official pVACtools
HCC1395 example outputs. Without using the pVACtools `Tier` as an input feature, the G2T score achieved:

- AUROC for pVACtools `Pass` versus all other tiers: **0.967868**
- Precision at 11: **0.636364**
- Recall at 11: **0.636364**
- Official `Pass` candidates recovered in the top 11: **7 of 11**
- Candidates made treatment-eligible: **0 of 359**
- Candidates blocked for absent normal-tissue safety and calibrated uncertainty evidence: **359 of 359**

This is a positive verification of parsing, normalization, deterministic ranking behavior, label isolation,
and fail-closed safety gates. It does not establish that the ranker predicts immune response or patient
benefit.

## Dataset and provenance

HCC1395 is a triple-negative breast-cancer cell line, paired with the HCC1395BL matched-normal B-lymphocyte
cell line. The SEQC2 consortium characterized this pair as a somatic-variant reference and published
high-confidence calls derived from multiple sequencing platforms and analysis centers.

The benchmark used the combined pVACseq aggregate and metrics files distributed in the pVACtools source
repository at commit `c76ea9d26d549d479affe9ce31f551295fadcde7`.

| Artifact | SHA-256 |
|---|---|
| `HCC1395_TUMOR_DNA.Combined.all_epitopes.aggregated.tsv` | `613329deafd16cd22c7285941cac9d0148476f93e8eada8bc70f08d0b9cd830f` |
| `HCC1395_TUMOR_DNA.Combined.all_epitopes.aggregated.metrics.json` | `e0b505d6754ead072403fe47633fb1f6f47be3c81a222560966662276c16b986` |

The documented HCC1395 course workflow was inspected at commit
`e8219708889092839d60ea13af31b002812d47f5`. It uses matched-normal DNA, tumor RNA evidence, GRCh38, and
the reported HLA alleles `HLA-A*29:02`, `HLA-B*45:01`, `HLA-B*82:02`, `HLA-C*06:02`, `DQA1*03:03`,
`DQB1*03:02`, and `DRB1*04:05`.

Sources:

- SEQC2 reference study: https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/
- pVACtools source and fixture: https://github.com/griffithlab/pVACtools
- pVACtools HCC1395 course material: https://github.com/griffithlab/pVACtools_Intro_Course
- pVACseq input documentation: https://pvactools.readthedocs.io/en/latest/pvacseq/input_file_prep.html
- pVACtools output interpretation: https://course.pvactools.org/understanding-pvactools-outputs.html

## Reference distribution

| pVACtools tier | Count |
|---|---:|
| Pass | 11 |
| Poor | 168 |
| NoExpr | 143 |
| PoorBinder | 21 |
| PoorPresentation | 6 |
| LowExpr | 5 |
| PoorImmunogenicity | 2 |
| Subclonal | 2 |
| PoorTranscript | 1 |
| **Total** | **359** |

## What was tested

1. **Ingestion and normalization.** All 359 aggregate rows were converted to the case schema; HLA names,
   event type, expression, allele expression, VAF-derived clonality, binding, presentation percentile,
   immunogenicity percentile, transcript priority, and peptide evidence were normalized.
2. **No evaluation-label leakage.** The pVACtools `Tier` value is stored under
   `annotations.external_reference_tier` only. An automated test changes the tier while keeping all source
   measurements fixed and confirms that every scoring input remains identical.
3. **Ranking agreement.** Scores were generated without the external tier and compared with `Pass` versus
   non-`Pass` labels. The comparison uses AUROC and precision/recall at the reference Pass count.
4. **Fail-closed behavior.** The source lacks evidence needed to claim normal-tissue safety and calibrated
   uncertainty. Conservative placeholders and explicit missing-feature annotations caused every candidate
   to fail those hard gates, even when its ranking score was high.
5. **Regression tests.** All 11 tests passed, including successful analysis and health API responses and a
   `422` response for an invalid payload. The server integration tests bound only to local loopback.

## Important limitations

- pVACtools tiers are themselves rule-based computational prioritization labels, not biological ground
  truth. Agreement measures implementation and heuristic concordance.
- This evaluation does not contain T-cell assays, immunopeptidomics confirmation, toxicity outcomes,
  treatment response, manufacturing results, or survival labels.
- HCC1395 is one cell-line pair and one cancer context. It cannot demonstrate generalization across human
  ancestry, HLA diversity, tumor types, sample quality, sequencing centers, or treatment modalities.
- DNA VAF is used as a provisional clonality proxy because purity, copy number, and cancer-cell-fraction
  estimates are not present in the aggregate fixture.
- Normal-tissue safety, self-homology, essentiality, calibrated uncertainty, and manufacturing assays remain
  required before any translational review. The importer does not invent these values.

## Reproduction

After obtaining the two pinned pVACtools fixture files, run:

```bash
PYTHONPATH=src python3 -m g2t import-pvacseq \
  HCC1395_TUMOR_DNA.Combined.all_epitopes.aggregated.tsv \
  HCC1395_TUMOR_DNA.Combined.all_epitopes.aggregated.metrics.json \
  --output work/validation/hcc1395_normalized.json

PYTHONPATH=src python3 -m g2t benchmark-pvacseq \
  work/validation/hcc1395_normalized.json \
  --output work/validation/hcc1395_benchmark.json

PYTHONPATH=src python3 -m unittest discover -s tests -v
```

The benchmark JSON contains the complete summary and the seven overlapping candidate identifiers. The
normalized case JSON also preserves source file digests, source thresholds, missing-feature declarations,
and raw values used by the adapter for auditability.

## Required next validation stages

Before any human study, the system needs a preregistered, independently reviewed protocol covering:

1. multiple retrospective cohorts with locked parameters and patient-level train/test separation;
2. orthogonal immunopeptidomics and T-cell assay endpoints;
3. calibrated uncertainty and subgroup performance across ancestry, HLA, center, and tumor type;
4. explicit normal-tissue expression, self-similarity, essentiality, and off-target analyses;
5. prospective silent validation, then regulatory and ethics review before any interventional use.
