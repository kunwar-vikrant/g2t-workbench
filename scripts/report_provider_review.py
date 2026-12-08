"""Render aggregate results; do not redistribute supplied matrices or source rows."""
from pathlib import Path
import html
import json

ROOT=Path('outputs/provider_review_20261123')
NEW=Path('outputs/assay_ranker_v03_20261123')

def read(p):return json.loads(p.read_text())
def put(name,value):
    with (ROOT/name).open('x') as f:f.write(value)
def main():
    old=read(ROOT/'evaluation.json');new=read(NEW/'evaluation.json')
    cat=read(ROOT/'complete_archive_catalog.json');cv=read(NEW/'development_cv.json')
    provenance=read(ROOT/'provenance.json');numeric=read(ROOT/'numeric_verification.json')
    software=read(ROOT/'software_verification.json')
    assert numeric['checks_passed'] and software['checks_passed']
    summary={'date':'2026-11-23','decision':'Do not promote the new learner; research use only.',
      'assay_label_provenance':'Provider-confirmed experimental immuno-assay outcomes; HLA restriction computationally inferred and included in the tested candidate.',
      'unknown_is_negative':False,'cohorts':cat['cohorts'],
      'full_hitide_frozen_composition':old['raw_score_metrics'],
      'full_hitide_unscored_known_outcomes':old['unscored_known_outcomes'],
      'confirmation_patients':new['patients'],'confirmation_rows':new['source_rows'],
      'confirmation_results':{k:{'raw':v['raw'],'macro_patient_ap':v['macro_patient_ap']} for k,v in new['reports'].items()},
      'selected_on_development_only':cv['selected'],
      'confirmation_status':'outcomes now inspected; not available as a fresh future test',
      'clinical_validation':False,'canine_validation':False,
      'source_archive_sha256':cat['source_sha256'],
      'numeric_verification_passed':True,'regression_tests_passed':software['tests_run'],
      'trained_provider_weight_files_received':0,
      'scope':'Joint peptide/HLA assay-result prediction, not a claim of genome-to-cure validation or reproduction of the provider model.'}
    put('summary.json',json.dumps(summary,indent=2,allow_nan=False)+'\n')
    cohort_rows=''.join(f'<tr><td>{html.escape(k)}</td><td>{v["files"]} / {v["files_with_data"]}</td><td>{v["rows"]:,}</td><td>{v["statuses"]["1"]:,}</td><td>{v["statuses"]["0"]:,}</td><td>{v["statuses"]["-1"]:,}</td></tr>' for k,v in cat['cohorts'].items())
    names={'old_composition':'Previous composition model','selected':'Development-selected learner','el_baseline':'EL-binding-only logistic baseline'}
    result_rows=''.join(f'<tr><td>{label}</td><td>{new["reports"][k]["raw"]["auroc"]:.3f}</td><td>{new["reports"][k]["raw"]["average_precision"]:.4f}</td><td>{new["reports"][k]["raw"]["brier"]:.5f}</td></tr>' for k,label in names.items())
    pins=provenance['environment']['selected_pins'] if 'environment' in provenance else None
    if pins is None:
        pins=next(v['selected_pins'] for v in provenance.values() if isinstance(v,dict) and 'selected_pins' in v)
    version_rows=''.join(f'<tr><td>{html.escape(k)}</td><td><code>{html.escape(v)}</code></td></tr>' for k,v in pins.items())
    body=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Assay validation — 23 November 2026</title><style>
body{{font:17px/1.6 system-ui,sans-serif;color:#152c38;background:#f3f6f7;margin:0}}main{{max-width:1060px;margin:auto;padding:36px 24px 80px}}h1{{font-size:2.5rem;line-height:1.15}}h2{{margin-top:2.4rem;line-height:1.25}}a{{color:#006e74}}.box{{background:white;border:1px solid #c9d5da;border-radius:12px;padding:22px;margin:20px 0}}.decision{{border-left:6px solid #b16416}}table{{border-collapse:collapse;width:100%;background:white}}th,td{{padding:11px;text-align:left;border-bottom:1px solid #dbe2e6}}th{{background:#e5edef}}.scroll{{overflow-x:auto}}code{{font-size:.84em;overflow-wrap:anywhere}}small{{color:#455c69}}li{{margin:.6rem 0}}</style>
<main><a href="/">← Workbench</a><p>RESEARCH USE ONLY · 23 NOVEMBER 2026</p><h1>Experimental labels accepted.<br>Generalization still needs work.</h1>
<div class="box decision"><strong>Decision: do not promote the new learner.</strong><p>The new files resolve an important label-provenance concern and permit fuller evaluation. On the reserved human cohort, the development-selected learner underperformed the EL-binding-only baseline. These results do not establish clinical benefit or canine performance.</p></div>
<h2>What the clarification establishes</h2><p>The provider confirms that 0/1 labels come from immuno-assays. Computationally inferred HLA restrictions do not turn these outcomes into computational labels: the assay tests the selected peptide–HLA candidate. A negative result can reflect failure at different stages and does not identify the failed mechanism. The <code>-1</code> sentinel remains unknown/untested.</p>
<p>This supports empirical evaluation of the joint assay-result prediction task. Assay-specific evidence is still needed to establish native tumor processing and presentation. Peptide/pMHC assay results alone do not validate raw variant calls, vaccine safety, or clinical efficacy. See the <a href="https://link.springer.com/article/10.1186/s13073-025-01592-9">provider study</a> and <a href="https://doi.org/10.1016/j.iotech.2025.101062">reserved-cohort study</a> for their assay contexts.</p>
<h2>Complete supplied archive</h2><p>All 131 tables were streamed and checked: 1,787,710 source rows, including 32 header-only NCI training files. These are source-row counts, not counts of unique laboratory experiments. NCI and TESLA sources were previously inspected; their inclusion does not create new independent tests.</p>
<div class="scroll"><table><thead><tr><th>Source</th><th>Files / nonempty</th><th>Rows</th><th>Positive</th><th>Negative</th><th>Unknown</th></tr></thead><tbody>{cohort_rows}</tbody></table></div>
<h2>Full HiTIDE panel: frozen previous model</h2><p>The complete supplied export contains 108,262 rows from 11 patients. The frozen adapter scored 102,024 rows, including 1,529 known outcomes: all 41 positives and 1,488 negatives. Another 34 experimental negatives were retained as unscored because required supported features were unavailable; 106,699 outcomes were unknown. Metrics condition on supported, assayed rows.</p>
<div class="box"><strong>AUROC 0.465 · average precision 0.0249</strong><p>The patient-bootstrap AUROC interval was 0.311–0.601 (500 resamples). The provided EL and BA rank comparators reached AUROC 0.672 and 0.690 on the same scored known rows. The composition model provides no convincing ranking benefit here.</p></div>
<p>This extends the panel for already inspected patients; it is not a fresh patient cohort. All 10,605 matching rows from the prior truncated export had identical labels and frozen scores. There were 1,524 unique consistent supported assay units; their AUROC was 0.464. The full supplied export is not asserted to reproduce the original paper's exact assay universe or processing version.</p>
<h2>New model experiment: patient-separated development</h2><p>Using NCI training data only, the experiment fitted on 45 patients (242,422 rows, 70 positives) and calibrated on 11 other patients (49,081 rows, 9 positives), after eligibility, deduplication and sequence-overlap filtering. Unknown outcomes were excluded. Five patient-grouped development folds selected a spline logistic model using EL rank, BA rank, RNA expression, length, hydrophobic fraction and mutant/wild-type difference. Training-only imputation and scaling, missing indicators and a binding-only comparator were frozen before the reserved responses were joined.</p>
<p>Development macro average precision was 0.1381 for EL-only, 0.1577 for ordinary biological-feature logistic regression and 0.1715 for the selected spline model. This experiment evaluates our new learner using supplied precomputed features; it does not reproduce the authors' trained NeoGuider model.</p>
<h2>Reserved test: 12 patients, 1,249 outcomes, 9 positives</h2><div class="scroll"><table><thead><tr><th>Model</th><th>AUROC ↑</th><th>Average precision ↑</th><th>Brier error ↓</th></tr></thead><tbody>{result_rows}</tbody></table></div>
<p>Metrics above use raw exported scores. AUROC measures ordering across all thresholds; average precision emphasizes retrieval of rare positives; Brier error measures probability error. An AUROC of 0.789 does not mean 78.9% clinical accuracy. The positive prevalence was 0.72%.</p>
<p>The selected model improved AUROC relative to the previous composition model, but average precision and calibration worsened. It also underperformed EL-only: its patient-bootstrap AUROC interval was 0.697–0.861, and its paired AUROC difference versus EL-only was −0.148 to −0.017. Calibration did not resolve the problem (selected calibrated Brier 0.03333 versus EL-only 0.00703). With only nine positives, estimates remain uncertain and are conditional on the source's candidate selection and assay setting.</p>
<div class="box"><strong>These reserved outcomes have now been inspected.</strong><p>The selection result is preserved without promoting a different model after seeing this test. The guarded runner blocks treating this cohort as a fresh confirmation again. Future tuning requires a new untouched confirmation cohort. Patient IDs and sequence filtering reduce leakage but do not prove absence of cross-study donor aliases or overlap in upstream predictor training.</p></div>
<h2>Software lineage and verification</h2><p>The environment export records package versions and builds, including those below. It was parsed as data and was not installed or executed. Neither the export nor the supplied ZIP contains trained model weights or their checksums; supplied features were evaluated without regenerating the original pipeline.</p><details><summary>Recorded dependency pins</summary><div class="scroll"><table><thead><tr><th>Package</th><th>Version and build</th></tr></thead><tbody>{version_rows}</tbody></table></div></details>
<p>All 101 regression tests passed. An independent reader checked the reserved workbook's identities, source feature columns and response labels for all 1,249 rows. Separate numeric equations replayed all 102,024 full-panel scores (maximum difference 2.23 × 10⁻¹⁶), both new model exports, and AUC/AP/Brier calculations. These checks establish implementation consistency, not biological or clinical validity. The original frozen packages and previous results remain preserved.</p>
<h2>Human and dog scope</h2><p>The new evidence is human. The canine evidence still lacks a usable patient-linked mutant-peptide/DLA cancer T-cell test panel with interpretable positive and negative outcomes. Human HLA performance cannot validate a canine DLA model.</p>
<p>The next useful experiment is a prospectively specified comparison against the EL-only baseline in a new cohort, using assay-matched features, patient-level separation and a fixed endpoint. Native tumor recognition, safety and treatment benefit require their own studies before patient use.</p>
<h2>Review files</h2><ul><li><a href="summary.json">Aggregate summary</a> · <a href="evaluation.json">Full HiTIDE evaluation</a></li><li><a href="assay-ranker/evaluation.json">Reserved-test evaluation</a> · <a href="assay-ranker/development_cv.json">Development selection</a></li><li><a href="numeric_verification.json">Independent numeric/source checks</a> · <a href="software_verification.json">Software regression checks</a></li><li><a href="README.txt">Reproduction notes</a> · <a href="/validation/patient-linked/">Previous report</a></li></ul><small>Supplied matrices and environment retained locally. No provider files republished and no new email sent. Historical reports may describe the former reserve as untouched; this report supersedes that status.</small></main></html>'''
    put('report.html',body)
    put('README.txt','''Provider assay review and human experiment — 23 November 2026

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
''')
    print('Wrote report.html, summary.json and README.txt')

if __name__=='__main__':main()
