"""Render aggregate diagnosis and model comparison without redistributing rows."""
import html,json
from pathlib import Path
from g2t.independent.core import write_new

OUT=Path('outputs/assay_development_v04_20261123')

def read(name):return json.loads((OUT/name).read_text())
def put(name,text):
    with (OUT/name).open('x') as f:f.write(text)
def main():
    audit=read('failure_audit.json');mechanism=read('mechanism_evidence.json');nested=read('nested_evaluation.json')
    secondary=read('secondary_evaluation.json');selection=read('final_selection.json');units=read('assay_unit_sensitivity.json')
    numeric=read('numeric_verification.json');software=read('software_verification.json')
    assert numeric['checks_passed'] and software['checks_passed']
    write_new(OUT/'failure_summary.json',{k:v for k,v in audit.items() if k!='source_expression_units'})
    a=nested['selected_procedure'];b=nested['el_baseline'];boot=nested['paired_bootstrap']['percentile_95']
    summary={'experiment':'assay-development-v04','date':'2026-11-23',
        'decision':'Promising human research challenger; retain binding-only comparator; no automatic replacement or clinical promotion.',
        'diagnosed_failure':mechanism,'final_selected':selection['selected'],
        'nested_internal_comparison':{k:{x:y for x,y in v.items() if x!='per_patient'} for k,v in [('new_procedure',a),('binding_only',b)]},
        'paired_internal_bootstrap':nested['paired_bootstrap'],
        'secondary_comparisons':{cohort:{name:{x:y for x,y in v['raw'].items() if x!='per_patient'} for name,v in details['reports']['all_supported'].items()} for cohort,details in secondary['cohorts'].items()},
        'all_secondary_outcomes_previously_inspected':True,'fresh_external_validation':False,
        'case_scorer_replaced':False,'clinical_validation':False,'canine_validation':False,
        'software_tests_passed':software['tests_run'],'independent_numeric_verification_passed':True,
        'interpretation':'Macro AP improved internally; top10 recall and Brier gains uncertain. Former-reserve top10 retrieval worsened despite higher AP. All metrics condition on supported experimentally assayed rows.'}
    write_new(OUT/'summary.json',summary)
    keys=[('macro_patient_ap','Patient-average AP ↑',4),('average_precision','Pooled AP ↑',4),
          ('macro_positive_patient_recall10','Recall in top 10, positive patients ↑',4),('auroc','Pooled AUROC ↑',4),('brier','Raw Brier error ↓',7)]
    internal_rows=''.join(f'<tr><td>{label}</td><td>{b[k]:.{digits}f}</td><td>{a[k]:.{digits}f}</td></tr>' for k,label,digits in keys)
    labels={'Muller-HiTIDE-test':'HiTIDE','Muller-NCI-test':'NCI test','Muller-TESLA-test':'TESLA',
            'former_reserved_12_patients':'Former reserve (12 patients)'}
    def secondary_rows(scope):
        rendered=[]
        for cohort,details in secondary['cohorts'].items():
            v=details['reports'][scope];s=v['selected']['raw'];e=v['el_baseline']['raw']
            rendered.append(f'<tr><td>{labels[cohort]}</td><td>{s["rows"]:,} / {s["positives"]}</td><td>{e["average_precision"]:.4f} → {s["average_precision"]:.4f}</td><td>{e["auroc"]:.4f} → {s["auroc"]:.4f}</td><td>{e["macro_positive_patient_recall10"]:.3f} → {s["macro_positive_patient_recall10"]:.3f}</td></tr>')
        return ''.join(rendered)
    table_head='<thead><tr><th>Inspected source</th><th>Rows / positives</th><th>AP, binding → new ↑</th><th>AUROC, binding → new ↑</th><th>Patient recall@10, binding → new ↑</th></tr></thead>'
    new12=secondary['cohorts']['former_reserved_12_patients']['reports']['all_supported']
    hit_a=sum(r['hits10'] for r in a['per_patient']);hit_b=sum(r['hits10'] for r in b['per_patient'])
    figures={name:sum(r['hits10'] for r in v['raw']['per_patient']) for name,v in new12.items()}
    body=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Failure analysis and model comparison — G2T</title><style>
body{{font:17px/1.65 system-ui,sans-serif;color:#183441;background:#f1f5f6;margin:0}}main{{max-width:1100px;padding:38px 24px 80px;margin:auto}}h1{{font-size:2.5rem;line-height:1.15;max-width:850px}}h2{{line-height:1.25;margin-top:2.5rem}}a{{color:#006c73}}.box{{background:white;border:1px solid #c8d5da;border-left:5px solid #23747c;border-radius:10px;padding:20px 24px;margin:24px 0}}.caution{{border-left-color:#a96c21}}table{{border-collapse:collapse;width:100%;background:white;font-size:.93em}}th,td{{padding:11px 13px;text-align:left;border-bottom:1px solid #d4e0e4}}th{{background:#e1ebee}}.scroll{{overflow-x:auto}}code{{font-size:.85em;overflow-wrap:anywhere}}small{{color:#455f6d}}li{{margin:9px 0}}.tag{{font-size:.8rem;letter-spacing:.1em;color:#3e606d}}</style>
<main><a href="/">← Workbench</a><p class="tag">HUMAN RESEARCH · 23 NOVEMBER 2026 · DEVELOPMENT v04</p>
<h1>Repaired an extrapolation failure.<br>Found a simpler research challenger.</h1>
<div class="box"><strong>EL rank plus bounded expression improved internal patient-average precision from 0.1381 to 0.1660.</strong><p>The nested selection procedure retrieved {hit_a} positive labels versus {hit_b} for binding-only when selecting ten assayed candidates per patient. Results support further research. Retrieval and probability improvements remain uncertain, and the app's original case scorer has not been replaced.</p></div>
<h2>Why the previous model failed</h2><p>The previous learner assigned an unbounded positive coefficient to mutant/wild-type sequence difference. During fitting, this fraction was usually about 0.1 and never exceeded 0.625. In the former reserve, 154 candidates exceeded that maximum; none was experimentally positive. The feature contributed an average of +6.73 to the log odds among the 20 highest-scoring candidates, overwhelming other evidence.</p>
<p>The old model gave 112 assay-negative candidates a score of at least 0.1; 94 of those were also beyond the fitting maximum. Replacing only this feature with its training median raised average precision from 0.0175 to 0.1592 on the inspected cohort; capping it at the training 1st–99th percentiles raised AP to 0.1624. These are post-hoc diagnostic interventions within the model, not independent validation or evidence that sequence difference is biologically harmful.</p>
<p>Other contributors remain possible. Candidate-selection rules and assay settings differ across studies. The fitting split contained 70 positives and the calibration split only 9. The provider's <code>Quantification</code> column differed from <code>Quant_with_TPM</code> in 8,188 of 292,495 supported known NCI training-export rows. A static review of <a href="https://github.com/XuegongLab/neoguider/blob/main/parse_netmhcpan.py">the upstream parser</a> shows peptide-associated abundance aggregation. This is a feature-definition concern, not a demonstrated unit-conversion error; the exact uploaded feature-generation snapshot is not established by this source review.</p>
<h2>What changed</h2><p>Nine predeclared choices compared binding-only with small logistic models using EL rank, BA rank, expression and an optional bounded mutation feature, at two regularization strengths. New models constrain stronger binding and higher expression to non-decreasing scores. Binding values are bounded by training minima/maxima, and expression and any mutation fraction by training 1st–99th percentiles. All medians, limits and scales are fitted on training patients only.</p>
<p>The NCI-only final selection was <code>{html.escape(selection['selected'])}</code>: EL rank plus expression, without the mutation-difference feature, free peptide-composition coefficients or splines. The numeric model export is retained locally in <code>models.json</code>. The binding-only implementation exactly reproduces the previous frozen binding-only scores.</p>
<h2>Internal assessment with nested patient separation</h2><p>Development used the original 45 NCI fitting patients: 242,422 supported assayed rows, 70 positives, 36 patients with positives. Five outer patient groups assessed the complete selection procedure; three inner patient folds chose the model and regularization without outer outcomes. Exact, one-edit and I/L sequence matches were purged from training at each boundary. The original 11 NCI calibration patients were excluded from selection and used only for final Platt calibration.</p>
<p>A challenger qualified in an inner comparison only if patient-average AP exceeded binding-only by more than 0.005 and positive-patient recall within ten candidates did not decrease. Otherwise the procedure fell back to binding-only. All five outer folds selected EL plus expression: three at C=0.1 and two at C=0.01.</p>
<div class="scroll"><table><thead><tr><th>Outer out-of-fold metric</th><th>Binding-only</th><th>New selection procedure</th></tr></thead><tbody>{internal_rows}</tbody></table></div>
<p>The paired patient-bootstrap interval for the AP difference was <strong>{boot['macro_ap_difference'][0]:+.4f} to {boot['macro_ap_difference'][1]:+.4f}</strong>. The recall@10 difference interval was {boot['macro_recall10_difference'][0]:+.3f} to {boot['macro_recall10_difference'][1]:+.3f}; its gain is uncertain. Brier-error differences also spanned zero. Pooled AUROC decreased slightly even as AP improved.</p>
<p>These 1,000-resample intervals describe this internal development comparison. They do not include uncertainty from changing training sets or fold assignments. NCI development has been reused, so even nested assessment cannot turn this into a new external confirmation.</p>
<h2>Already-inspected cohorts: secondary checks</h2><p>Final model choices were frozen from NCI development before scoring these panels. Their outcomes were all inspected previously, and the former reserve failure informed the repair design. These comparisons are exploratory and cannot establish independent generalization.</p>
<div class="scroll"><table>{table_head}<tbody>{secondary_rows('all_supported')}</tbody></table></div>
<div class="box caution"><strong>The new model does not dominate binding-only.</strong><p>On the former reserve, average precision rose from 0.0703 to 0.1528, but the top-ten lists found only {figures['selected']} positive labels versus {figures['el_baseline']} for binding-only. Positive-patient recall@10 fell from 0.639 to 0.472. On NCI test, raw Brier error worsened slightly. Preserve the comparator and choose a shortlist budget before the next experiment.</p></div>
<p>All metrics condition on supported rows with experimental outcomes. Unknown candidates were excluded, never treated as negatives. Shortlist results within the assayed subset do not establish precision or recall across the full untested candidate pool. Patient-average AP and recall average patients with positives; shortlist precision averages all patients. Source rows may repeat assay units.</p>
<details><summary>Sequence-disjoint sensitivity</summary><p>The sensitivity analysis excluded 31 HiTIDE rows, 1,447 NCI-test rows, 5 TESLA rows and no former-reserve rows matching fitting/calibration sequences. Patient aliases and overlap in upstream predictor training remain unresolved.</p><div class="scroll"><table>{table_head}<tbody>{secondary_rows('sequence_disjoint_sensitivity')}</tbody></table></div></details>
<p>Assay-unit sensitivity collapsed repeated patient/peptide/HLA units using a source-ID rule independent of scores and labels. No conflicting labels were found. The former reserve contains 1,241 unique units rather than 1,249 rows, and HiTIDE 1,524 rather than 1,529. The complete unique-unit comparison is linked below.</p>
<h2>Scores still need calibration evidence</h2><p>The final model's raw mean score on the former reserve was 0.00237 against observed prevalence 0.00721. NCI-derived Platt calibration lowered it further to 0.00147. Raw Brier error was 0.00695 and calibrated Brier 0.00700. Thus, avoiding high false scores has not established accurate individual probabilities. These remain research ranking scores.</p>
<h2>Verification and use</h2><p>All {software['tests_run']} software tests passed, including new checks for loss gradients, coefficient directions, training-only clipping, missing inputs, human-only guards and exact baseline reproduction. Separate equations reproduced all new exported final-model scores and independently recomputed metrics on 242,422 internal out-of-fold rows and 249,149 secondary rows counting repeated sensitivity panels. Recorded inner/outer patient boundaries and final preprocessing statistics were also checked. Outer-fold fits were not independently retrained.</p>
<p>Research use: compare the saved challenger and binding-only on a new prospectively specified cohort, with a fixed assay endpoint and candidate budget. Keep the new cohort's responses inaccessible until the comparison is frozen. The present experiment establishes neither clinical usefulness nor canine performance.</p>
<h2>Evidence and reproduction</h2><ul>
<li><a href="summary.json">Aggregate summary</a> · <a href="failure_summary.json">Failure audit</a> · <a href="mechanism_evidence.json">Outlier mechanism counts</a></li>
<li><a href="nested_evaluation.json">Nested internal evaluation and uncertainty</a> · <a href="final_selection.json">Final NCI-only selection</a></li>
<li><a href="secondary_evaluation.json">All inspected secondary results</a> · <a href="assay_unit_sensitivity.json">Unique-unit sensitivity</a></li>
<li><a href="numeric_verification.json">Independent numeric verification</a> · <a href="software_verification.json">Software regression checks</a></li>
<li><a href="expression_difference_detail.json">Expression-column differences</a> · <a href="README.txt">Reproduction notes</a> · <a href="/validation/provider-review/">Previous frozen experiment</a></li></ul>
<small>Primary context: <a href="https://doi.org/10.1016/j.iotech.2025.101062">Ketelaars assay cohort</a> and <a href="https://link.springer.com/article/10.1186/s13073-025-01592-9">NeoGuider methods</a>. This is our new model experiment, not a reproduction of the authors' trained model. Supplied matrices, caches and row-level predictions remain local. No new email or external data transfer.</small></main></html>'''
    # Derive diagnostic numbers from preserved evidence rather than editorial rounding.
    body=body.replace('94 of those',str(mechanism['old_high_score_negative_and_above_fit_max'])+' of those')
    replacement=audit['feature_perturbations_diagnostic_only']['mutant_WT_difference_fraction']
    body=body.replace('0.1624',f"{replacement['clip_training_1_99_diagnostic']['average_precision']:.4f}")
    put('report.html',body)
    put('README.txt','''Assay development v04 — human research only — 23 November 2026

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
''')
    print('Wrote aggregate summary, report and reproduction notes')

if __name__=='__main__':main()
