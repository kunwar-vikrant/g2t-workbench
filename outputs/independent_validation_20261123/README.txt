Human and dog research validation — 23 November 2026

OPEN report.html for the readable findings. In the workbench, choose
"Human & dog validation results" (restart the server after this update).

The original candidate-scoring app is unchanged. human-peptide-composition-lr-01
is a separate experimental baseline and was not promoted into that app.
No canine workbench model was evaluated. Neither species is clinically validated.

FROM THE PROJECT ROOT (Python 3.12 environment):
PYTHONPATH=src work/modeling-venv/bin/python scripts/fetch_independent_sources.py

To reproduce, choose an EMPTY new output folder; never replace human_peptide_01:
PYTHONPATH=src work/modeling-venv/bin/python -m g2t independent human-freeze work/independent_validation_20261123/improve_data.zip outputs/new_human_reproduction
PYTHONPATH=src work/modeling-venv/bin/python -m g2t independent human-evaluate work/independent_validation_20261123/improve_data.zip outputs/new_human_reproduction

This is only a reproduction: CEDAR outcomes are now inspected, and a new folder
does not make this an untouched test. Do not tune on these outcomes and claim
the same set as independent confirmation. External patient IDs remain unknown.

Dog binding source adapter (choose a NEW JSON output):
PYTHONPATH=src work/modeling-venv/bin/python -m g2t independent canine-audit work/independent_validation_20261123/canine_00104_supplement.zip outputs/new_dog_audit.json

Future dog score-file evaluation:
PYTHONPATH=src work/modeling-venv/bin/python -m g2t independent canine-evaluate outputs/independent_validation_20261123/canine_binding_audit.json path/to/dog_scores.json outputs/new_dog_evaluation.json

Dog score JSON must declare species "canine", endpoint "dla_binding" OR
"stable_dla_complex", model {id, artifact_sha256, training_data_provenance,
source_overlap_review}, and rows [{record_id, species, endpoint, peptide,
molecule, score}]. Copy assay identities from the chosen endpoint's records;
provide real predictions from the declared model. Scores must be finite [0,1].
Do not treat affinity in nM as a calibrated probability. Provenance declarations
are recorded, not automatically certified. Outcomes in this panel are already
known; evaluation is retrospective and only addresses binding, not cancer.

Dependencies: scripts/requirements-research.txt and the captured runtime in
human_peptide_01/plan.json. No downloaded pickle or source code was executed.
Raw archives remain under work/independent_validation_20261123. The bundle
contains only the three exact original human members used and the original
dog supplement, alongside source code, tests and results. Check source licenses
before redistributing datasets. SHA-256 pins are in download_manifest.json.
