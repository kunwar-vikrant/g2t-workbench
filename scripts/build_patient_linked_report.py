"""Build a reviewable report and requests; do not modify any frozen models."""
from html import escape
import json
from pathlib import Path
from g2t.independent.core import write_new

ROOT=Path('outputs/patient_linked_validation_20261123')


def main():
    evaluation=json.loads((ROOT/'human_model_02/evaluation.json').read_text())
    cv=json.loads((ROOT/'human_model_02/development_cv.json').read_text())
    clean=json.loads((ROOT/'unexposed_subset_evaluation.json').read_text())
    sources=json.loads((ROOT/'source_qualification.json').read_text())
    dog=json.loads((ROOT/'canine_linked_audit.json').read_text())
    uncertainty=json.loads((ROOT/'absolute_uncertainty.json').read_text())
    software=json.loads((ROOT/'software_verification.json').read_text())
    numeric=json.loads((ROOT/'numeric_verification.json').read_text())
    if not (software['checks_passed'] and numeric['checks_passed']):raise ValueError('verification did not pass')
    selected=cv['selected'];primary=evaluation['reports']['Muller-HiTIDE-test'];m=primary['models']['selected']['raw']
    status={'human_linked_sources_obtained':4,'human_linked_patient_ids':23,
        'canine_linked_participant_ids':22,'canine_dc_restimulated_pool_assays':7,
        'selected_human_model':selected,'improved_candidate_selected':selected!='composition_lr',
        'demonstrated_predictive_improvement':False,
        'primary_conditional_auroc':m['auroc'],
        'unexposed_patient_secondary_auroc':clean['models']['selected']['raw']['auroc'],
        'complete_independent_human_validation':False,'canine_peptide_model_fitted':False,
        'canine_cancer_peptide_validation':False,'clinical_validation':False,
        'automatic_promotion':False,'all_prior_models_preserved':True,'software_tests_passed':software['tests_run'],
        'blockers':['Original HiTIDE candidate panel is incomplete in accessible ranked exports; prior CEDAR exposure detected.',
                    'No challenger beat the simpler baseline in development-only patient CV; external HiTIDE performance is near chance.',
                    'Canine sources report pooled whole-antigen outcomes without mutant peptide/DLA pairs; one source has conflicting responder counts.']}
    write_new(ROOT/'validation_status.json',status)
    human_request='''DRAFT ONLY — no message has been sent.

Subject: Deidentified complete HiTIDE candidate/assay tables for independent research validation

For the corresponding authors of Müller et al., Immunity 2023
https://doi.org/10.1016/j.immuni.2023.09.002
and Zhao et al., Genome Medicine 2026
https://doi.org/10.1186/s13073-025-01592-9

We are evaluating a research-only neoepitope ranking model. The accessible
NeoGuider Supplementary Data contain top1000 candidate exports per patient.
For the 11 HiTIDE IDs, these exports supply 10,605 candidates and 1,214 records
with known source labels; the original Table S1 summarizes 107,697 candidates
and 1,552 tested records. Length/reprocessing filters also differ, so these are
not interchangeable panels. Several original Figshare links return HTTP403.

Could you provide a permitted complete version of Neopep_data_org.txt and the
associated original tested-candidate panel, including all tested negatives and
explicit untested/unknown records, before ranking truncation? Requested fields:
study and pseudonymous patient IDs, mutant/WT peptide, HLA restriction versus
predicted assignment, mutation identity, assay and source-row identifiers,
testing-selection rules, minigene/peptide assay outcomes separately, replicate
information, response thresholds, assay timing/treatment context, expression
units/methods, and feature-generation software/weights/training provenance.

Please include mapping of patient aliases across publications/cohorts and
confirm permitted research use and redistribution. Direct identifiers, names,
birth dates and raw identifiable genomic files are not requested. A source
version/checksum and data dictionary would be valuable. Existing public
summaries, performance ranks and untested candidates cannot substitute for
individual positive/negative assay outcomes.

These previously inspected cohorts will not be described as pristine future
confirmation data. A genuinely new study/assay cohort would be preferable for
final confirmation after model revision.
'''
    canine_request='''DRAFT ONLY — no message has been sent.

Subject: Dog-linked cancer antigen T-cell assay data and availability of peptide deconvolution

For the corresponding authors listed in:
https://doi.org/10.1158/1078-0432.CCR-13-3042
https://doi.org/10.1016/j.omton.2026.201282

We located dog-linked cancer T-cell results, but they use whole-antigen peptide
pools. The CSPG4 study identifies seven dogs in its DC-restimulated context,
with responses in dogs 2 and 7. The AAV melanoma paper links eight dog profiles
but its text gives differing responder summaries (6/8, 7/8 and an each-dog
statement). We have preserved unknown/ambiguous labels and have not fitted a
canine individual-peptide model from these pool-level outcomes.

Could you share permitted deidentified per-dog/per-pool/per-timepoint numeric
assay data, background controls, replicate information, response thresholds,
treatment context and clarification of those responder summaries? Was DLA
typing performed, and were positive pools deconvoluted to individual peptides?
If so, please include exact tested sequences and restrictions, all measured
positive/negative/unknown outcomes, and links to the dog/sample/study ID.

For personalized neoantigen research, please clarify whether any somatic
mutant/WT peptide pairs were tested and linked to tumor/normal evidence. We
recognize these studies target shared TAAs, so mutation-level labels may not
exist. Missing individual-peptide measurements would require new experiments;
they cannot be reconstructed from pooled ELISpot totals or clinical survival.

Please include study/dog alias mappings across follow-ups, source versions,
data dictionaries and permitted research/redistribution terms. Owner names,
addresses, exact dates of birth and direct clinical identifiers are not needed.
'''
    for name,text in [('human_data_request.txt',human_request),('canine_data_request.txt',canine_request)]:
        with (ROOT/name).open('x',encoding='utf-8') as stream:stream.write(text)
    rows=''.join(f'<tr><td>{escape(k)}</td><td>{r["patients"]}</td><td>{r["assayed_rows"]}</td><td>{r["models"]["selected"]["raw"]["positives"]}</td><td>{r["models"]["selected"]["raw"]["auroc"]:.3f}</td><td>{r["models"]["selected"]["raw"]["average_precision"]:.3f}</td></tr>' for k,r in evaluation['reports'].items())
    cvrows=''.join(f'<tr><td>{escape(k)}</td><td>{r["macro_patient_ap"]:.4f}</td></tr>' for k,r in cv['candidates'].items())
    priorrows=''.join(f'<tr><td>{escape(k)}</td><td>{v["sequence_match_rows_by_type"].get("exact",0)}</td><td>{len(v["patients_with_any_match"])}</td></tr>' for k,v in sources['prior_cedar_exposure'].items())
    ci=uncertainty['available_HiTIDE']['percentile_95']['auroc']['interval'];cci=uncertainty['secondary_unexposed_patients']['percentile_95']['auroc']['interval']
    html=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Patient-linked human and dog validation</title>
<style>body{{font:16px/1.65 system-ui,sans-serif;max-width:1060px;margin:32px auto;padding:0 24px;color:#1b2b3c;background:#f6f8fa}}h1,h2{{line-height:1.25}}h2{{margin-top:36px}}.status{{border-left:5px solid #b86225;padding:18px 24px;background:#fff0dc}}table{{border-collapse:collapse;width:100%;background:white}}th,td{{text-align:left;vertical-align:top;padding:11px;border-bottom:1px solid #d4dde5}}th{{background:#e7edf2}}a{{color:#075d83}}.scroll{{overflow:auto}}code,pre{{font-size:13px}}pre{{white-space:pre-wrap;background:#e8edf2;padding:16px;overflow-wrap:anywhere}}</style>
<h1>Patient-linked human and dog validation</h1><p>Public-source research audit and frozen model comparison · 23 November 2026</p>
<div class="status"><strong>Useful linked evidence was found. A predictive improvement was not demonstrated.</strong>
The baseline beat all three challengers on the predeclared development metric. Its conditional HiTIDE test AUROC is {m['auroc']:.3f}, consistent with chance. Canine whole-antigen pool outcomes cannot validate a mutant-peptide/DLA model. No model was promoted into treatment use.</div>
<h2>What changed</h2><p>New source adapters preserve study and patient IDs, assay contexts, explicit unknown outcomes and source rows. Four fixed human model candidates were compared using five patient-group folds; fit/calibration patients were separate, and training sequences matching external or validation sequences were purged. Numeric weights, source/code hashes and predictions were frozen before local external outcome decoding. Earlier frozen models remain intact.</p>
<p>The richer candidates added mutant/WT and position features, a regularized forest, and documented NetMHCpan4.1 EL/BA percentiles. No source author prediction, rank, cumulative-positive column or test-derived training feature was used. The percentile candidate has incomplete upstream weight/training lineage, so it cannot establish fully independent end-to-end accuracy.</p>
<h2>Development comparison</h2><table><tr><th>Fixed candidate</th><th>Macro patient average precision</th></tr>{cvrows}</table>
<p>The highest development macro patient AP was obtained by <code>{escape(selected)}</code>. AP is averaged over patients with positives. These CV results selected the model and are not an unbiased estimate of its final performance. The selected artifact has the same feature type as the old baseline, refitted on this experiment’s fit patients. It is not a numerical improvement to the earlier model.</p>
<h2>Patient-linked human outcomes</h2><div class="scroll"><table><tr><th>Cohort</th><th>Patients</th><th>Assayed rows</th><th>Positive rows</th><th>AUROC</th><th>Average precision</th></tr>{rows}</table></div>
<p>HiTIDE is the primary autologous screening context. Ott and Carreno involve vaccination; Stronen involves healthy-donor T cells recognizing patient tumor antigens. Those endpoints are kept separate. The HiTIDE primary AUROC patient-bootstrap 95% interval is [{ci[0]:.3f}, {ci[1]:.3f}], using 1,000 resamples. The interval includes 0.5. No clinical-benefit inference follows.</p>
<p>The HiTIDE export has 10,605 available candidates: 1,214 known outcomes and 9,391 untested/unknown outcomes. Unknowns remain unknown. The model’s top ten per patient contain zero known hits and 85 unknown outcomes among 110 selections; this cannot be reported as zero true hits or as a measured treatment success rate. Per-patient bounds are in the saved evaluation.</p>
<p>Source <code>VALIDATED=-1</code> is never converted to a negative. Calibration was fitted on 14 separate development patients. On assayed HiTIDE rows the calibrated mean score is {primary['models']['selected']['calibrated']['mean_score']:.1%}, versus {m['prevalence']:.1%} observed positives. These are assay-context scores, not probabilities of treatment response.</p>
<h2>Why these are still conditional tests</h2><p>The accessible source files are the authors’ ranked top1000 exports. Original Müller Table S1 summarizes 107,697 HiTIDE candidate rows and 1,552 tested rows across 11 IDs. The reprocessed exports have different length/filter scope and omit candidates, so those denominators cannot be treated as one complete panel. The original Figshare matrix could not be fetched (HTTP403). No unobserved candidate or negative outcome was fabricated.</p>
<p>Prior CEDAR exposure also matters:</p><table><tr><th>Source</th><th>Exact prior-peptide matching rows</th><th>Patients with any exact/one-edit/I-L match</th></tr>{priorrows}</table>
<p>Before decoding the external outcomes, a secondary subset was recorded excluding entire HiTIDE patients with any detected prior CEDAR match. It contains five patients, 578 assayed rows and 18 positives. AUROC is {clean['models']['selected']['raw']['auroc']:.3f}, with patient-bootstrap interval [{cci[0]:.3f}, {cci[1]:.3f}] ({uncertainty['secondary_unexposed_patients']['percentile_95']['auroc']['usable_replicates']}/1,000 usable draws). This is a small secondary conditional subset. No detected sequence match is not proof of universal patient independence, and truncation remains.</p>
<h2>Dog-linked cancer T-cell evidence</h2><table><tr><th>Study</th><th>Linked participants</th><th>Recovered evidence</th><th>Individual-peptide model eligibility</th></tr>
<tr><td><a href="https://doi.org/10.1158/1078-0432.CCR-13-3042">Riccardo et al., CSPG4</a></td><td>14</td><td>Seven dogs assayed in the DC-restimulated pool context: two detectable responses, five nondetectable; seven remain unknown in this context.</td><td>No individual mutant/WT peptide–DLA labels.</td></tr>
<tr><td><a href="https://doi.org/10.1016/j.omton.2026.201282">Ghersa et al., AAV melanoma</a></td><td>8</td><td>Linked clinical profiles and GP100/Tyr/TRP-1 pool assay protocol. Text gives 6/8, 7/8 and an each-dog response statement; labels preserved as ambiguous.</td><td>Raw per-dog assay values are upon request; pool-level outcomes and missing DLA/peptide restriction block model fitting.</td></tr></table>
<p>These are real canine cancer T-cell studies, unlike the earlier viral DLA-binding benchmark. They target shared tumor antigens, and their pooled outcomes do not identify which individual peptide was recognized. No human predictor was applied to dogs and no canine peptide model was fitted. Access to raw pool data alone may still be insufficient: individual-peptide deconvolution and DLA typing may require new experiments.</p>
<h2>Concrete missing-data requests</h2><p><a href="human_data_request.txt">Human data request draft</a> · <a href="canine_data_request.txt">Canine data request draft</a>. Both specify the papers, missing fields, assay/context definitions and source discrepancies. <strong>No messages have been sent.</strong> Direct identifiers are not requested. Future confirmation after model changes needs a new untouched cohort; these inspected observations cannot be relabelled as new confirmation data.</p>
<h2>Verification and files</h2><p>{software['tests_run']} automated checks passed without skips. Independent numeric replay has maximum absolute error zero, patient splits are disjoint, and the prior model fingerprints and registry event chain are unchanged. These are software checks, not biological success.</p>
<p><a href="human_model_02/evaluation.json">Human evaluation</a> · <a href="human_model_02/development_cv.json">Development comparison</a> · <a href="unexposed_subset_evaluation.json">Secondary subset</a> · <a href="source_qualification.json">Source and exposure audit</a> · <a href="canine_linked_audit.json">Canine evidence</a> · <a href="software_verification.json">Software checks</a> · <a href="numeric_verification.json">Numeric checks</a> · <a href="README.txt">Reproduction instructions</a></p>
<p>Primary data sources: <a href="https://doi.org/10.1186/s13073-025-01592-9">NeoGuider Supplementary Data</a>, <a href="https://doi.org/10.1016/j.immuni.2023.09.002">Müller et al. original summaries</a> and <a href="https://doi.org/10.3389/fimmu.2024.1360281">IMPROVE development data</a>. Original downloaded artifacts remain unchanged; source hashes and attribution are recorded. Previous report: <a href="/validation/">earlier peptide benchmark</a>.</p></html>'''
    with (ROOT/'report.html').open('x',encoding='utf-8') as stream:stream.write(html)
    instructions='''PATIENT-LINKED RESEARCH VALIDATION — 23 November 2026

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
'''
    with (ROOT/'README.txt').open('x',encoding='utf-8') as stream:stream.write(instructions)
    print(json.dumps(status,indent=2))


if __name__=='__main__':main()
