"""Package code/results and unchanged experimental tables, not full articles."""
import json
from pathlib import Path
import zipfile
from g2t.independent.core import file_hash

ROOT=Path('outputs/patient_linked_validation_20261123')
RAW=Path('work/patient_linked_validation_20261123')
DEST=ROOT/'patient_linked_validation_researcher_bundle.zip'


def main():
    files={}
    for p in ROOT.rglob('*'):
        if p.is_file() and p.suffix!='.zip':files[str(p)]=p
    for p in Path('src/g2t').rglob('*.py'):files[str(p)]=p
    for name in ['pyproject.toml','tests/test_cohort_validation.py','scripts/requirements-research.txt',
                 'scripts/audit_patient_linked_sources.py','scripts/build_patient_linked_report.py',
                 'scripts/fetch_patient_linked_sources.py','scripts/verify_patient_linked_numerics.py',
                 'scripts/evaluate_unexposed_patients.py','scripts/patient_linked_uncertainty.py','scripts/package_patient_linked_results.py']:
        p=Path(name);files[str(p)]=p
    for name in ['freeze.json','joined_outcomes.json']:
        p=Path('outputs/independent_validation_20261123/human_peptide_01')/name;files[str(p)]=p
    for name in ['neoguider_supplementary_data.zip']+[f'muller_table_s{i}.xlsx' for i in range(1,5)]:
        p=RAW/name;files[str(p)]=p
    with zipfile.ZipFile(DEST,'x',zipfile.ZIP_DEFLATED) as bundle:
        for name,path in sorted(files.items()):bundle.write(path,name)
        bundle.writestr('BUNDLE_INVENTORY.json',json.dumps({n:file_hash(p) for n,p in files.items()},indent=2))
        bundle.writestr('START_HERE.txt','''Open outputs/patient_linked_validation_20261123/report.html.

RESULT: model improvement not demonstrated; HiTIDE performance is near chance.
Dog-linked T-cell evidence was located, but pool-level outcomes do not supply
individual mutant-peptide/DLA training labels. No clinical validation achieved.

This ZIP includes all Python modules needed for the new human experiment,
focused tests, source checksums, frozen predictions, evaluations and unchanged
human experimental data tables. Original whole canine articles are not bundled;
the recovered dog-level factual records, source URLs and audit are included.
Original downloaded sources remain in the original project workspace.

To reproduce in a new extracted folder with Python 3.12:
python3.12 -m venv work/modeling-venv
work/modeling-venv/bin/python -m pip install -r scripts/requirements-research.txt
PYTHONPATH=src work/modeling-venv/bin/python scripts/fetch_patient_linked_sources.py --human-only

The last command verifies included tables and downloads the checksum-pinned
~99 MiB IMPROVE training archive. Never load downloaded pickle/RData/code.
Read outputs/patient_linked_validation_20261123/README.txt for freeze/evaluate
commands using a NEW empty run directory. Reproduction is not a new test.

PYTHONPATH=src work/modeling-venv/bin/python -m unittest discover -s tests -p test_cohort_validation.py -v

The original app UI, previous large raw datasets and old research registry are
in the original project. Captured full-suite/registry checks are supplied here;
the bundle's focused tests do not reproduce that older complete suite.

Research-data terms and attribution are in source_qualification.json. Data
request drafts have not been sent. Complete canine validation may require new
individual-peptide assays and DLA typing, not only access to existing raw pools.
''')
    print(DEST.resolve(),DEST.stat().st_size)


if __name__=='__main__':main()
