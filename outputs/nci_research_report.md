# NCI mutation window model evaluation

The new registry and model-development workflow passed software checks and produced a frozen research
baseline on real public NCI data. It is not clinically validated. Exploratory ranking improved over the
available expression-only baseline, but probability estimates overpredict observed assay recognition.
More than half of the test candidates lack experimental outcomes.

## Data and analysis scope

The source is Jared Gartner's NIH Figshare v2 Nmer training and test data associated with the
[Nature Cancer study](https://doi.org/10.1038/s43018-021-00197-6). The
[training artifact](https://ndownloader.figshare.com/files/26042741) contains 4,904 mutation-window
records from 70 published patient IDs, including 139 source-annotated CD8 responses. The separate
[test artifact](https://ndownloader.figshare.com/files/26040932) contains 8,782 records from 26 IDs.
NCI artifacts are CC BY 4.0 and credited to Jared Gartner. This run does not reproduce the paper's model.

The unit is a source mutation/transcript window, not a proven minimal peptide/HLA pair. Inputs were
gene-expression decile, exome VAF decile, RNA variant-detection flag, sequence length, and hydrophobic
fraction. Binding, HLA restriction, presentation, and safety measurements are absent and were not invented.
The smaller Nmer tables were used; the multigigabyte minimal-peptide feature tables were not ingested.

TESLA S4 was registered as already inspected and was not pooled into training or reused as a fresh
test. Three TESLA assay-row sequences occur within NCI training windows, reinforcing the need for
cross-study overlap checks. Cross-study patient aliases and upstream NetMHCpan training overlap remain
unresolved. The original HCC1395/TESLA v0.2 scoring implementation is unchanged.

## Overlap controls and model training

Published patient IDs do not overlap between NCI train and test. Nevertheless, 27 test rows have exact
window matches in training and 20 have single-substitution matches; these counts overlap. The label-free
purge removed 36 unique development records, retaining 4,868. Training uses test features only for this
disclosed transductive exclusion. Whole-window matching can miss shared embedded minimal epitopes.

The final fit used 3,972 records from 56 patients, including 106 positive responses. Calibration used
894 records from 14 different patients, including 27 positives. Two additional overlapping fitting rows
were removed against calibration windows. Five patient-grouped CV folds selected logistic regularization
`C=0.1` from `[0.1, 1, 10]` using development average precision. CV training partitions also underwent
sequence overlap purges. Median imputation, missing indicators and standardization were fitted only
on fitting rows. Calibration used a separate-patient Platt model. Coefficients and partitions are exported
as JSON; no executable model serialization is required.

All 8,782 test predictions were frozen before the local evaluation attempt. A 277-residue canonical
window was retained after pre-lock QC, and five pairs of identical windows at different source mutations
remain separate assay units. Neither high predicted scores nor these exports grant treatment eligibility.

## Outcome schema amendment

The original strict evaluator refused the test source: training labels use `CD8`/`-`, but test labels use
`1`/`0`/`unscreened`. Diagnosis exposed 46 positive, 3,722 negative and 5,014 unscreened test rows.
The 46 positives agree with the paper's reported test neoepitopes, but the unassayed rows cannot be
assumed negative. Their outcomes remain null.

A separate post-freeze amendment records the corrected encoding and available-case population.
The original model, transforms, selected hyperparameter and all frozen probabilities were preserved.
The amendment and source hashes are in the registry and evaluation JSON. This analysis is therefore
exploratory after outcome inspection, not fully prespecified confirmation or independently blinded
external validation. No test-result tuning was performed.

## Screened subset results

Only 3,768 of 8,782 test records, or 42.9%, have experimental labels. Both models below are evaluated
on exactly those same records from all 26 patients, with 46 positives (1.22% prevalence).

| Metric on screened rows | Frozen model | Expression decile baseline |
| --- | ---: | ---: |
| AUROC | 0.849911 | 0.816829 |
| Average precision | 0.056809 | 0.033872 |
| Precision among top 10 per patient | 7.31% | 6.54% |
| Positive assay units among those 260 selections | 19 | 17 |
| Mean patient recall among top 10 | 45.51% | 34.62% |

The model's patient-cluster bootstrap 95% interval is 0.7912–0.8948 for AUROC and 0.0400–0.1195 for
average precision (200 replicates). The paired AUROC difference interval includes zero
(-0.00287 to 0.06892); so does the top-10 precision difference (-0.02308 to 0.03846). The exploratory
paired AP difference interval is positive (0.00786–0.08256). These intervals do not remove selection
bias, correct multiple comparisons, or establish general superiority.

Binding and presentation baselines cannot be compared because this source lacks those measurements.
These figures are ranking metrics, not percentages of patients cured or probabilities of vaccine success.

## Full candidate coverage and probability reliability

Selecting the top 10 from all frozen candidates produces 260 selections: 223 have assay labels and
37 are unscreened. There are 16 observed positive assay units. Without imputing unknown outcomes,
full-candidate selection precision is bounded by 6.15%–20.38%; a single full-cohort precision estimate
is not justified. The screened-only table above is a different selection population.

The screened-subset Brier score is 0.012715 and ten-bin calibration error is 0.012444. A descriptive
constant predictor set to the test prevalence would have Brier score about 0.012059, which is better.
That reference uses test labels and is not a deployable trained baseline. The model overpredicts
responses despite separate-patient calibration; expression-balanced development negatives and source
population differences limit probability transfer. Do not interpret its output as clinical likelihood.

## Software verification and deliverables

The verification script independently reconstructs the exported prediction equation, checks ranking
and Brier metrics against scikit-learn, verifies the source/event hash chain, checks disjoint fit and
calibration patients, and confirms that the original v0.2 scoring fingerprint is unchanged. The complete
regression suite, including localhost API tests, passed 49 tests with no skips in the modeling environment.
The read-only spreadsheet workflow preserved the original TESLA workbook and missing observations.

Relevant outputs are `nci_locked_protocol.json`, `nci_window_model.json`,
`nci_frozen_predictions.json`, `nci_window_screened_evaluation.json`,
`research_dataset_inventory_final.json`, `nci_u1_overlap_audit.json`,
`tesla_nci_overlap_audit.json`, and `research_verification_checks.json` in this directory.
The pre-lock QC record is `nci_qc_prelock.md`; the original context-free imports remain preserved as
superseded audit history. The active imports have the `v2-u1` suffix.

The local SQLite registry and raw source snapshots are under `work/research-registry`. Hash chaining
does not provide an independent timestamp or protect against a trusted administrator replacing the
entire registry. A new registry or dataset name cannot make these now-inspected outcomes scientifically
untouched. Use a genuinely new, externally curated cohort for the next confirmatory study.
