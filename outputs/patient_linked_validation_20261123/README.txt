PATIENT-LINKED RESEARCH VALIDATION — 23 November 2026

Open report.html. Status: no demonstrated model improvement; human predictive
performance insufficient; canine individual-peptide model not trainable from
recovered pool-level data. All earlier frozen models remain unchanged.

The new experiment is separate from the original app candidate-scoring model.
Study/patient IDs are preserved. All inspected cohorts are now used/known,
including the five-patient secondary subset; they are not future untouched data.

FROM THE PROJECT ROOT, using Python 3.12:
python3.12 -m venv work/modeling-venv
work/modeling-venv/bin/python -m pip install -r scripts/requirements-research.txt
For the source-summary audit also install openpyxl==3.1.5.

Verify/download recorded source files (including the ~99 MiB training archive):
PYTHONPATH=src work/modeling-venv/bin/python scripts/fetch_patient_linked_sources.py
Included original HTML/XML bytes are preferred because live HTML can change;
changed sources require fresh review and must not silently replace recorded files.

Reproduce training with a NEW empty directory (existing artifacts never replaced):
PYTHONPATH=src work/modeling-venv/bin/python -m g2t patient-linked freeze work/independent_validation_20261123/improve_data.zip work/patient_linked_validation_20261123/neoguider_supplementary_data.zip outputs/reproduction_patient_linked
PYTHONPATH=src work/modeling-venv/bin/python -m g2t patient-linked evaluate work/patient_linked_validation_20261123/neoguider_supplementary_data.zip outputs/reproduction_patient_linked

Focused regression checks:
PYTHONPATH=src work/modeling-venv/bin/python -m unittest discover -s tests -p test_cohort_validation.py -v

Core methods and source hashes are in human_model_02/plan.json and freeze.json.
No downloaded model pickle/code was executed. Model exports are numeric JSON;
every export was checked against sklearn when fitted. Independent numerical
checks recompute actual selected-model scores and AUC/AP/Brier from sources.

The original project contains the earlier model registry, examples and complete
regression suite. This result bundle includes all Python modules for this new
experiment and its focused tests, plus original sources and recorded checks;
it does not include the ~99 MiB training archive or the old registry. Source
fetching retrieves the pinned original training archive. Data-use terms and
attribution are in source_qualification.json; review before redistribution.

human_data_request.txt and canine_data_request.txt are ready-to-review drafts.
No author contact or access request was submitted. Dog peptide-level assays may
not exist in the cited pool-level studies and may require new measurements.
