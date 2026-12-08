Provider assay review and human experiment — 23 November 2026

Decision: research only; do not promote the new learner.
The supplied 0/1 labels are experimental; -1 remains unknown/untested.
This is not a reproduction of the authors' trained model or a clinical/canine validation.
Read report.html, summary.json and the linked evaluation files together.

The provider ZIP/env are user-supplied files in Downloads, not redistributed here.
Input hashes and dependency build pins are retained in local provenance.json.
No downloaded code or Conda environment was executed.

Run from the original project with PYTHONPATH=src and the modeling environment:
python -m g2t.provider_review freeze /path/to/archive.zip /path/to/freeze.env_export.yml /new/output
python -m g2t.provider_review evaluate /path/to/archive.zip /new/output
python -m g2t.provider_review catalog /path/to/archive.zip /new/output

The new human test outcomes are now inspected. Numerical replay only:
python scripts/run_assay_ranker.py --reproduction freeze /path/to/archive.zip /new/ranker/output
python scripts/run_assay_ranker.py --reproduction evaluate /new/ranker/output
The original reserve plan/features/workbook and original frozen model dependencies must remain available.
Do not overwrite existing outputs. Exact reproduction requires recorded package versions.
For independent checks, scripts/verify_provider_results.py needs numpy, scipy and openpyxl.
Its output uses exclusive creation; existing evidence should be preserved rather than overwritten.

The app's original case scorer has not been replaced by this experimental learner.
Raw uploads, expanded row-level predictions, and row-level source labels are not included in a shareable summary.
No new email sent. No source data transferred externally.
