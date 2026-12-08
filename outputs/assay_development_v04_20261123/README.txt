Assay development v04 — human research only — 23 November 2026

Outcome: diagnosed unbounded mutation-difference extrapolation in v03.
Nested NCI development supports a simpler EL-rank-plus-expression challenger.
It does not dominate binding-only across metrics and is not promoted into the case scorer.
All secondary cohorts, including the former 12-patient reserve, are already inspected.
No fresh external confirmation, clinical validation or canine validation is claimed.

Read report.html and summary.json first. Raw provider files/caches/row-level predictions
are local evidence and are not for redistribution without an appropriate basis.
models.json is a numeric export of our models, not the authors' trained weights.
Inputs are the existing six internally transformed features. Do not feed the workbench's
normalized case-payload scores into this model: those are a different input contract.
The final selected model uses log10(EL percentile+0.001) and log1p(provider Quantification),
training-derived bounds, median imputation, missing indicators and fixed standardization.
Expression semantics across studies need confirmation; scores are not validated probabilities.

From the original project root, verify preserved results (read-only on repeat):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src work/modeling-venv/bin/python scripts/run_assay_development_v04.py verify

To replay the same inspected-data experiment into a NEW empty output directory:
... scripts/run_assay_development_v04.py develop --output outputs/v04_replay_NEW
... scripts/run_assay_development_v04.py secondary --output outputs/v04_replay_NEW
... scripts/run_assay_development_v04.py verify --output outputs/v04_replay_NEW
Use the same environment prefix shown above. This reuses the existing local checksum-verified
cache and original v03 dependencies. It is numerical replay, never fresh validation.
Recorded runtime versions are in plan.json. Preserve all original source files, frozen
artifacts, manifests and the reserve-outcome exposure ledger. Do not delete old evidence.

Implementation:
scripts/prepare_assay_development.py — local provider cache and post-failure audit
scripts/assay_ranker_v04_models.py — constrained, bounded numeric logistic models
scripts/develop_assay_ranker_v04.py — NCI-only nested selection and secondary analyses
scripts/verify_assay_development_v04.py — independent equations and split/metric checks
scripts/assay_unit_sensitivity_v04.py — descriptive duplicate-unit sensitivity

Primary inference unit: supported experimentally assayed source peptide-HLA row.
Unknown -1 labels stay unknown. Macro AP/recall average positive-bearing patients.
Top-ten retrieval is conditional on the assayed subset, not the full untested candidate pool.
Bootstrap intervals describe this internal experiment and omit refitting/fold-choice uncertainty.
No model was selected from secondary outcome scores; the failure-informed feature design
still prevents interpreting those panels as untouched external confirmation.
