# Research registry and model development

The research command manages curated experimental datasets and trains a separate mutation-window or
peptide/HLA ranking baseline. It does not sequence DNA, call variants, design an mRNA product, or
authorize a patient treatment. Its trained model is not connected to the browser's v0.2 eligibility gates.

## Inspect the completed run

From the project directory, the existing isolated environment can run the new commands:

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/research-registry list

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/research-registry verify

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/research-registry show nci-window-model-01

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/research-registry show nci-window-test-01-screened-evaluation
```

`--output FILE` goes before the research action. Exports use exclusive creation and will not overwrite
an existing file. `show` can recover an already registered plan, model, amendment, or report if export
failed. The registry API also refuses replacing a dataset or model under an existing identifier.

The completed NCI source is now inspected. The API refuses further held-out training/evaluation using
that source or the same known test patients. Renaming a dataset does not restore holdout status.
Replaying the files in another registry remains a retrospective reproduction, not a new independent test.

## Add a new research dataset

Curate original source measurements and experimental labels into the strict contract implemented in
`src/g2t/research/registry.py`. Every record needs a stable source-row ID, pseudonymous subject ID,
canonical sequence, explicit assay context, HLA restriction when the unit is peptide/HLA, and all
supported feature keys. Use null for absent measurements; do not create normalized biological scores.
The source URL, exact SHA-256, version, license, feature methods and units, and unresolved predictor
training overlap are mandatory. Separate studies must use explicit subject namespaces; an absent
sequence match does not prove that renamed patients are independent.

Register labeled development data and a label-omitted test dataset from separate source artifacts:

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/new-study register training.json --source original_training_file \
  --role development

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/new-study register test_features.json --source original_test_file \
  --role sealed_test
```

Use `inspected_evaluation`, not `sealed_test`, for any cohort whose outcomes influenced development.
The local source snapshot may itself contain public labels. Omitting them from imported features is
a workflow control, not cryptographic blinding. Institutional studies need independent custodians,
access controls, consent review, and externally registered protocols.

The current sequence limit is 8–512 canonical amino acids; peptide/HLA records are limited to 30.
Larger or ambiguous windows fail import. Do not truncate them or silently change the assay unit.
Patient/sequence/HLA/context duplicates with conflicting measurements or labels fail curation.
Known aliases can be passed to the Python overlap API; the CLI audit does not currently import alias maps.

## Lock the analysis and train

```bash
PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/new-study audit TRAINING_ID TEST_ID

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/new-study lock-plan TRAINING_ID TEST_ID PLAN_ID

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/new-study train PLAN_ID MODEL_ID

PYTHONPATH=src work/modeling-venv/bin/python -m g2t research \
  --registry work/new-study freeze-test MODEL_ID RUN_ID
```

The locked plan fixes the feature transforms, random seed, five patient-grouped CV folds, three
regularization candidates, separate 20% calibration-patient partition, average precision as primary
metric, top 10 per patient, and 200 patient-cluster bootstrap replicates. At least 10 retained development
patients and both outcome classes in the fitting/validation/calibration partitions are required.

All fitting transforms use fitting rows only. Exact, single-substitution, single-indel, I/L-equivalent,
and known-patient overlaps are removed from training, not the held-out data. This uses label-free test
features for a disclosed transductive purge. Study, assay unit, endpoint and label definitions must be
reviewed before comparing cohorts. Cross-unit audits report sequence containment but do not make
different assay units interchangeable. Models export numeric JSON weights, not executable pickles.

## Evaluate experimental outcomes

For fully assayed new cohorts, `evaluate-test RUN_ID outcomes.json --source ORIGINAL_TEST_FILE` accepts
a JSON array containing exactly `record_id`, `subject_id`, `peptide`, and a literal boolean `label` for
every original row. It requires matching frozen identities, source checksum, model and analytical code.
Unknown outcomes cannot be submitted as false, silently excluded, or treated as untested negatives.
Once the reveal is committed, the cohort is inspected even if a later calculation fails.

The pinned NCI test file needs the separate `scripts/evaluate_nci_screened.py` adapter. Its original
strict import expected the training encoding and correctly stopped on numeric test labels. The amended
adapter maps source `1`/`0` to true/false and `unscreened` to null, preserves all frozen predictions,
records the post-outcome protocol amendment, evaluates screened rows only, and reports full-cohort
top-k coverage and bounds. The original `evaluate-nci` command deliberately remains strict and does
not accept this mixed-outcome source. Do not change the locked research code to bypass its checks.

For future partially assayed cohorts, specify missing-outcome handling with a data curator before
opening test labels. The NCI amendment is exploratory and is not a substitute for that protocol.

## Dependencies and verification

The recorded modeling run used Python 3.12 with pinned NumPy, SciPy and scikit-learn dependencies in
`scripts/requirements-research.txt`. Install them in a separate Python 3.12 environment for reproduction.
The read-only TESLA registry adapter uses the optional pandas/openpyxl validation environment instead.

`scripts/verify_research_run.py` checks the saved coefficients with a separately rebuilt equation,
compares AUROC/AP/Brier against scikit-learn, verifies registry integrity and unchanged v0.2 code, and
runs all regression tests. Local API tests require loopback permission. `make test` without optional
modeling dependencies skips the optional model tests rather than installing packages into the app.

Registry hashes detect accidental/local alterations through the supported API. A filesystem/database
administrator remains trusted and could replace a registry or recompute its entire hash chain.

## Required evidence before patient use

The next scientific milestone is a genuinely new, externally curated cohort with complete assay labels,
matched assay units, audited patient/predictor training overlap, and a protocol finalized before labels
are opened. Correct patient/sample pairing, variant calling and HLA QC, experimental presentation and
T-cell testing, normal-tissue cross-reactivity, clinical governance, and manufacturing validation remain
separate requirements. No rank, hash, or favorable retrospective metric establishes a personalized cure.

## Apply the existing model to a different cohort

Use the separate `g2t external` workflow described in `outputs/external_runner_guide.md`. It reuses the
saved coefficients and transforms without changing the original research package or retraining against
the new cohort. The synthetic rehearsal in `outputs/external_software_rehearsal` demonstrates the
protocol, freeze, outcome join and reporting flow; it is not a new biological test.
