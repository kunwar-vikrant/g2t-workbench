"""Publish a readable, honest summary without altering frozen experiments."""
from html import escape
import json
from pathlib import Path
import zipfile

from g2t.independent.core import code_hash, file_hash, write_new
from g2t.independent import human, canine

ROOT=Path('outputs/independent_validation_20261123')
RAW=Path('work/independent_validation_20261123')


def main():
    result=json.loads((ROOT/'human_peptide_01/evaluation.json').read_text())
    model=json.loads((ROOT/'human_peptide_01/model.json').read_text())
    plan=json.loads((ROOT/'human_peptide_01/plan.json').read_text())
    frozen=json.loads((ROOT/'human_peptide_01/freeze.json').read_text())
    if frozen['code_hash']!=code_hash():raise ValueError('analytical source changed')
    for name,sha in frozen['files'].items():
        if file_hash(ROOT/'human_peptide_01'/name)!=sha:raise ValueError('frozen file changed')
    dog=json.loads((ROOT/'canine_binding_audit.json').read_text())
    verification=json.loads((ROOT/'software_verification_full.json').read_text())
    if not verification['checks_passed']:raise ValueError('software verification must pass without skips')
    numeric=json.loads((ROOT/'numeric_verification.json').read_text())
    if not numeric['checks_passed']:raise ValueError('numerical verification must pass')
    files=[]
    for name,url,sha,publication,license_note in (
        ('improve_data.zip',human.SOURCE,human.ARCHIVE_SHA256,human.PAPER,
         'Article CC BY 4.0; repository/data archive has no separately verified license here. Retain attribution and check source terms before redistribution.'),
        ('canine_00104_supplement.zip',canine.URL,canine.SHA256,canine.PAPER,'Article/supplement CC BY 4.0; Sun et al., Cells 2023.')):
        path=RAW/name
        if file_hash(path)!=sha:raise ValueError('source archive changed')
        files.append({'file':name,'source_url':url,'publication':publication,'sha256':sha,
                      'bytes':path.stat().st_size,'local_path':str(path.resolve()),'license_note':license_note})
    manifest={'date':'2026-11-23','sources':files,'member_sha256':plan['member_sha256'],
        'acquisition':'Original public archives fetched and checked; no downloaded source code, pickle, RData or pretrained weights executed.',
        'selection_review':[
            {'source':'IMPROVE development + CEDAR authors export','decision':'separate human peptide benchmark',
             'gap':'external patient and publication IDs absent; patient/study independence unverified'},
            {'source':'Sun et al. 2023 Table S1','decision':'canine DLA binding component dataset',
             'gap':'18 preselected peptides, one allele, mostly viral; no installed canine predictor or cancer T-cell outcomes'},
            {'source':'Kaabinejadian et al. 2026 tumor ligand Data S2–S6','decision':'previous presentation-positive audit retained',
             'gap':'detected ligands do not supply assayed T-cell negative examples'},
            {'source':'Previously inspected NCI held-out table','decision':'reproduction only',
             'gap':'already used and inspected; cannot become an independent test again'},
            {'source':'Canine glioma NanoString public files','decision':'gene-count audit only',
             'gap':'not mutation-level vaccine target outcomes'},
            {'source':'MHCflurry DLA historical audit','decision':'reviewed as a possible future canine predictor, not installed or substituted',
             'url':'https://www.openvax.org/mhcflurry/dla_validation.html',
             'gap':'official audit reports unresolved complete lineage and zero verified-disjoint samples; execution support is not independence'}]}
    write_new(ROOT/'download_manifest.json',manifest)
    primary=result['reports']['primary_rank_el_lt_2']; m=primary['model']; rank=primary['provided_rank_el_ranking_comparator']
    status={'human_original_window_model':'unchanged; no new compatible independent cohort validated it',
        'human_new_peptide_model':'weak external-source discrimination and poor calibration; not promoted',
        'human_patient_study_independence':'unresolved',
        'canine_binding':'source adapter and retrospective evaluator ready; no workbench model tested',
        'canine_cancer_t_cell_recognition':'not validated; suitable independent assayed cohort not obtained',
        'clinical_use':False,'raw_sequencing_validated':False,'vaccine_or_drug_efficacy_validated':False,
        'software_checks_passed':verification['checks_passed'],'tests_run':verification['tests_run']}
    write_new(ROOT/'validation_status.json',status)
    human_rows=''.join(f'<tr><td>{escape(name)}</td><td>{r["model"]["rows"]:,}</td><td>{r["model"]["positives"]}</td><td>{r["model"]["auroc"]:.3f}</td><td>{r["model"]["average_precision"]:.3f}</td><td>{r["model"]["prevalence"]:.1%}</td></tr>' for name,r in result['reports'].items())
    limits=''.join(f'<li>{escape(s)}</li>' for s in result['limitations'])
    source_rows=''.join(f'<tr><td><a href="{escape(s["source_url"])}">{escape(s["file"])}</a></td><td>{s["bytes"]:,}</td><td class="hash">{s["sha256"]}</td></tr>' for s in files)
    interval=primary['uncertainty_vs_constant']['model_minus_baseline_percentile_95']['auroc']['interval']
    html=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Human and dog validation</title><style>
body{{font:16px/1.65 system-ui,sans-serif;color:#182a39;background:#f7f8fa;max-width:1050px;margin:30px auto;padding:0 22px}}h1,h2{{line-height:1.2}}h2{{margin-top:32px}}.callout{{border-left:5px solid #bd6826;background:#fff1df;padding:18px 22px}}table{{width:100%;border-collapse:collapse;background:white}}th,td{{text-align:left;border-bottom:1px solid #d6dfe5;padding:11px;vertical-align:top}}th{{background:#e8edf1}}a{{color:#075e87}}.scroll{{overflow:auto}}.hash{{font:11px monospace;overflow-wrap:anywhere}}code,pre{{font-size:13px}}pre{{white-space:pre-wrap;overflow-wrap:anywhere;background:#e8edf1;padding:16px}}small{{color:#425463}}
</style><h1>Human and dog validation</h1><p>Public research data review · 23 November 2026</p>
<div class="callout"><strong>The workbench is not validated for selecting a cancer treatment.</strong>
The new human peptide baseline has weak discrimination and poor calibration. Canine binding data are available, but no canine workbench predictor was evaluated. Neither species has vaccine-efficacy validation.</div>
<h2>What was actually tested in humans</h2><p>A separately named baseline, <code>{human.MODEL_ID}</code>, was fitted on {model['training_rows']:,} experimental peptide records ({model['training_positives']} positives) from {len(model['training_patients'])} patients in the IMPROVE authors’ development data. It uses peptide composition, length and HLA categories, with no pretrained predictor, RNA/VAF imputation or inferred patient genomics.</p>
<p>Thirty-seven training rows with one-edit external sequence matches were removed. All external records remain. Parameters, source/code hashes, model weights and predictions were saved before the local outcome-evaluation step. The archive is public and includes outcomes: this is a retrospective local freeze, not a prospective blinded study. The earlier mutation-window model is unchanged and is not validated by this experiment.</p>
<div class="scroll"><table><tr><th>External cohort</th><th>Records</th><th>Positive</th><th>AUROC</th><th>Average precision</th><th>Positive fraction</th></tr>{human_rows}</table></div>
<p>In the primary RankEL-filtered cohort, the model’s mean score is <strong>{m['mean_score']:.1%}</strong>, versus <strong>{m['prevalence']:.1%}</strong> observed positives. These outputs cannot be interpreted as personal response probabilities. Brier error is {m['brier']:.4f}; a frozen training-prevalence constant gives {primary['training_prevalence_baseline']['brier']:.4f}, while the descriptive test-prevalence constant gives {m['test_prevalence_constant_brier_descriptive_only']:.4f} (the latter uses test outcomes and is not a deployable baseline).</p>
<p>The source’s supplied RankEL comparator has AUROC {rank['auroc']:.3f}, above this baseline’s {m['auroc']:.3f}. Its full training lineage was not independently audited, so this comparison is descriptive. The peptide-family bootstrap interval for model AUROC minus constant-score AUROC is [{interval[0]:.3f}, {interval[1]:.3f}]. <strong>This is not a patient confidence interval:</strong> patient/study dependence is unknown.</p>
<p>The source archive contains 3,545 rows, with 2,594 meeting its RankEL &lt; 2 filter. The paper reports a final cohort of 2,436. We retain the archive cohort and record this mismatch; these results do not reproduce the paper’s exact cohort or its IMPROVE model. There are 190 repeated peptide/HLA rows in the full archive. External patient/publication identifiers are absent, so independence cannot be fully established.</p>
<h2>What is ready for dogs</h2><p>The original <a href="{canine.PAPER}">Sun et al. 2023</a> supplement supplies 18 in-vitro refolding experiments for <strong>DLA-88*001:04</strong>. The PDF table and its footnotes were visually reviewed. The assay adapter preserves source rows because the short name TSV9 occurs twice for different sequences.</p>
<table><tr><th>Observed category</th><th>Peptides</th><th>Any binding endpoint</th><th>Stable-complex endpoint</th></tr><tr><td>Strong, ++</td><td>12</td><td>Positive</td><td>Positive</td></tr><tr><td>Weak, +-</td><td>2</td><td>Positive</td><td>Negative</td></tr><tr><td>No binding, --</td><td>4</td><td>Negative</td><td>Negative</td></tr></table>
<p>All 18 were selected as predicted strong binders in the source study. The 12/18 stable and 14/18 any-binding fractions describe that selected panel; they are <strong>not workbench accuracy</strong>. There are no per-peptide numeric predictions in this table to calculate ranking accuracy for the source predictor. These are mostly viral peptides and one self peptide, with no canine cancer T-cell labels.</p>
<p>A species-aware evaluator now accepts a future canine binding model’s score file, demands matching peptide/DLA/endpoint identities and model provenance, and reports the retrospective scope. It rejects human scores and T-cell claims. No human model was applied to dogs. The earlier four-dog tumor-ligand data remain presentation-positive evidence; unobserved peptides are not fabricated negatives.</p>
<h2>What must happen before stronger claims</h2><ol><li>Obtain patient/publication-linked independent human assays with the intended clinical assay context. Use a new untouched confirmation cohort for any model improved after this experiment.</li><li>Obtain a canine predictor with audited training lineage, and a separate canine cancer panel with typed DLA, dog/study IDs and actual positive, negative and unknown T-cell outcomes. The 18-peptide binding panel is only a component test.</li><li>Validate sequencing/variant calling, tumor specificity and normal-tissue evidence separately. Candidate immune recognition, treatment safety and clinical benefit need their own experimental and clinical evidence.</li></ol>
<h2>Software and reproducibility</h2><p>{verification['tests_run']} automated checks passed without skips. The old registry event chain and original scoring fingerprint are intact; the old saved numerical predictions reproduce exactly. New checks cover species/endpoint rejection, explicit unknown labels, source-index parsing, row identity, overlap purging, training-only preprocessing and freeze integrity. Passing software tests does not establish biological performance.</p>
<p>Read the saved <a href="human_peptide_01/evaluation.json">human results</a>, <a href="canine_binding_audit.json">dog assay audit</a>, <a href="software_verification_full.json">software checks</a>, <a href="download_manifest.json">source manifest</a> and <a href="README.txt">reproduction instructions</a>.</p>
<h2>Limits of the human result</h2><ul>{limits}</ul>
<h2>Unchanged source archives</h2><div class="scroll"><table><tr><th>Original source</th><th>Bytes</th><th>SHA-256</th></tr>{source_rows}</table></div>
<p>Human primary source: <a href="{human.PAPER}">Borch et al., Frontiers in Immunology 2024</a>; <a href="https://github.com/SRHgroup/IMPROVE_paper">authors’ data repository</a>. Canine primary source: <a href="{canine.PAPER}">Sun et al., Cells 2023, Table S1</a>. Raw files are retained unchanged. See manifest for attribution and reuse terms.</p></html>'''
    # Relative links work in the standalone report; app has fixed aliases only.
    with (ROOT/'report.html').open('x',encoding='utf-8') as stream:stream.write(html)
    instructions='''Human and dog research validation — 23 November 2026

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
'''
    with (ROOT/'README.txt').open('x',encoding='utf-8') as stream:stream.write(instructions)
    bundle=ROOT/'independent_validation_results.zip'
    with zipfile.ZipFile(bundle,'x',zipfile.ZIP_DEFLATED) as archive:
        for p in sorted(ROOT.rglob('*')):
            if p.is_file() and p!=bundle:archive.write(p,'results/'+str(p.relative_to(ROOT)))
        for p in sorted(Path('src/g2t/independent').glob('*.py')):archive.write(p,str(p))
        for p in (Path('tests/test_independent.py'),Path('scripts/fetch_independent_sources.py'),Path('scripts/verify_independent_numerics.py'),Path(__file__),Path('scripts/requirements-research.txt')):
            archive.write(p,str(p))
        with zipfile.ZipFile(RAW/'improve_data.zip') as source:
            for member in (human.TRAIN,human.TEST,human.TEST_FEATURES):archive.writestr('original_sources/'+member,source.read(member))
        archive.write(RAW/'canine_00104_supplement.zip','original_sources/canine_00104_supplement.zip')
    print(json.dumps({'report':str((ROOT/'report.html').resolve()),'bundle':str(bundle.resolve()),'status':status},indent=2))


if __name__=='__main__':main()
