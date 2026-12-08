PUBLIC HUMAN AND CANINE CANCER DATA REANALYSIS
Run date: 23 November 2026

Start with report.html. This package contains real downloaded public research
artifacts, not synthetic patients. It does not contain a treatment recommendation,
manufacturable vaccine, or evidence that this software benefits a patient.

RESULTS

Human: the NCI test table was downloaded again and its published checksum checked.
The existing model was applied without retraining. All 8,782 predictions match
the original saved predictions exactly. Among 3,768 experimentally annotated
records from 26 patients, there are 46 positives; 5,014 unscreened records remain
unknown. AUROC is 0.849911 and average precision is 0.056809. This is a repeat of
an already-inspected retrospective analysis, not new external validation.

Canine: five original tumor-peptide tables cover four tumor subjects and five
immunopurification experiments. The 12,779 rows passed sequence and length checks.
Per-experiment TAA peptide counts sum to 273, matching the paper's reported number;
deduplicating across experiments gives 243 distinct sequences. The gene union is
179, matching the paper. Eleven separately downloaded gene-panel files matched
repository MD5s and each yielded 814 probe records. No treatment-effect inference
was made from those raw, unnormalized counts.

The canine sources do NOT validate the saved human model: species, assay unit,
endpoint and required mutation features differ. Presentation-positive peptides
are not tested T-cell positives/negatives. Canine model inference was not run.

DOWNLOADS AND LIMITS

download_manifest.json lists all 17 verified artifacts with URLs, sizes, hashes,
roles and licenses. Original downloaded bytes are unchanged. Failed/empty
responses from the attempted NeoRanking/HiTIDE lookup and Europe PMC supplementary
service are excluded from the source data. The publisher spreadsheets were used
instead of the failed Europe PMC response. No repository restriction was bypassed.

The original model, original research registry and earlier predictions were not
modified. software_verification.json records 68 passing regression tests with no
skips, including localhost API tests and independent numerical checks.

The HTML report was checked against generated results programmatically. No claim
of a browser-based visual review is made.

REPRODUCTION

Run the scripts from the original G2T project workspace. Human replay requires
the existing provenance registry under work/research-registry and the optional
modeling environment. Canine XLSX extraction requires pandas/openpyxl; the
recorded run used the bundled Python environment. Existing result files are not
overwritten. Select a new output path for a rerun; the human replay also writes
human_replayed_predictions.json beside that output.

The data/result archive is not a standalone clinical application. It does not
include the full prior registry or all prior provenance snapshots.

SOURCES AND ATTRIBUTION

Jared Gartner, NIH Figshare, Nmer test source v2, file 26040932, CC BY 4.0.
Associated publication: https://doi.org/10.1038/s43018-021-00197-6

Saghar Kaabinejadian and colleagues, iScience 2026, original Data S2-S6.
https://doi.org/10.1016/j.isci.2026.115975
The publication specifies CC BY-NC-ND 4.0. Original spreadsheets are unchanged;
the analysis is a noncommercial research audit and does not relicense them.

H. Mendez-Gomez, Harvard Dataverse, doi:10.7910/DVN/5ZECKM v1, CC0 1.0.
Associated publication: https://doi.org/10.1136/jitc-2025-011817

Muller et al., Immunity 2023: https://doi.org/10.1016/j.immuni.2023.09.002
Investigated for independent human data; inaccessible mutation files were NOT used.

BOTTOM LINE

Real human model results are numerically reproducible. Real canine data can be
audited and published descriptive findings checked. New independent model
validation for both species and any personalized-treatment benefit remain unproven.
