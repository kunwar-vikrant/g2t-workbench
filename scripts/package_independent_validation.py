"""Package results plus all Python modules needed to reproduce the experiment."""
from pathlib import Path
import zipfile

ROOT=Path('outputs/independent_validation_20261123')
RAW=Path('work/independent_validation_20261123')
DEST=ROOT/'independent_validation_researcher_bundle.zip'


def main():
    with zipfile.ZipFile(DEST,'x',zipfile.ZIP_DEFLATED) as bundle:
        for path in sorted(ROOT.rglob('*')):
            if path.is_file() and path.suffix!='.zip':bundle.write(path,str(path))
        for path in sorted(Path('src/g2t').rglob('*.py')):bundle.write(path,str(path))
        for path in (Path('pyproject.toml'),Path('tests/test_independent.py'),
                     Path('scripts/requirements-research.txt'),Path('scripts/fetch_independent_sources.py'),
                     Path('scripts/build_independent_validation_report.py'),Path('scripts/verify_independent_numerics.py'),Path(__file__)):
            bundle.write(path,str(path))
        with zipfile.ZipFile(RAW/'improve_data.zip') as source:
            for name in ('data/01_data/01_Validated_neoepitopes.txt','data/01_data/01_cedar_benchmark_neoepitopes.tsv','data/02_feature_data/02_Benchmark_neoepitopes_calculated_features.tsv'):
                bundle.writestr('original_source_members/'+name,source.read(name))
        bundle.write(RAW/'canine_00104_supplement.zip','work/independent_validation_20261123/canine_00104_supplement.zip')
        bundle.writestr('START_HERE.txt','''Open outputs/independent_validation_20261123/report.html for results.

To reproduce the NEW peptide experiment after extracting this ZIP:
1. Use Python 3.12: python3.12 -m venv work/modeling-venv
2. work/modeling-venv/bin/python -m pip install -r scripts/requirements-research.txt
3. PYTHONPATH=src work/modeling-venv/bin/python scripts/fetch_independent_sources.py
   This fetches the original ~99 MiB authors archive and checks its pinned hash.
   The exact three members used are already included for inspection, but the
   runner requires the full original archive hash. Download no trained pickle.
4. Read outputs/independent_validation_20261123/README.txt for freeze/evaluate
   commands using a NEW empty output directory. No original files are replaced.
5. PYTHONPATH=src work/modeling-venv/bin/python -m unittest discover -s tests -p test_independent.py -v

This bundle contains all Python modules needed for the new experiment and its
12 focused tests. Original app examples, UI files, old research registry, large
earlier raw datasets and their full regression suite are in the original project,
not this bundle. Captured earlier-model integrity and full-suite results are
provided as evidence. Do not interpret those as clinical validation.

The public CEDAR outcomes have now been inspected. Reproduction is not a new
independent test, and patient/study independence remains unresolved. The canine
binding data do not validate cancer immunogenicity or any workbench dog model.
Review dataset reuse terms in download_manifest.json before redistribution.
''')
    print(DEST.resolve(),DEST.stat().st_size)


if __name__=='__main__':main()
