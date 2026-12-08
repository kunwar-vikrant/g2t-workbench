"""Development-only model comparison and pre-reserved patient confirmation.

Provider matrices are data, never executable. Models use numeric JSON exports.
HiTIDE is already inspected and is not the confirmation cohort for this run.
"""
from __future__ import annotations
from collections import Counter,defaultdict
from datetime import datetime,timezone
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import GroupKFold

from g2t.independent.core import AA,digest,file_hash,metrics,write_new
from g2t.research.overlap import SequenceIndex
from g2t.provider_review.review import ARCHIVE_SHA,ENV_SHA,inventory,source_rows,response,feature_row

RESERVE=Path('outputs/research_outreach_20261123/reserve_plan.json')
FEATURES=Path('outputs/research_outreach_20261123/ketelaars_candidate_features.json')
TEST_XLSX=Path('work/research_outreach_20261123/ketelaars_supplementary_tables.xlsx')
KINDS=('el_only_lr','bio_lr','bio_spline_lr')
PLAN={'experiment':'assay-ranker-v03','species':'human','unit':'source peptide-HLA candidate',
 'development':'provider Muller-NCI-train only; experimental labels 0/1; -1 excluded as unknown',
 'confirmation':'12 patients/1249 rows reserved in the earlier outreach audit; do not use HiTIDE or any confirmation labels for model selection',
 'split':'calibration n=max(5,floor(patients/5)) by SHA256(9023:patient); other patients for five-fold GroupKFold',
 'candidates':list(KINDS),'selection':'highest development CV macro patient AP on patients with positive assays, fixed candidate order for ties',
 'features':'NetMHCpan EL and BA percentile log10(rank+0.001); log1p expression TPM; peptide length; hydrophobic fraction; mutant/WT Hamming fraction; explicit missing indicators',
 'spline_features':'fixed hinges: log percentile knots -2,-1,0,1; log expression knots 0,2,4,6; no test-fitted knots',
 'fit':'unweighted L2 LR C=0.1, lbfgs, max_iter=2000, tol=1e-5, seed9023; medians/scales fitted on training rows only',
 'deduplication':'collapse identical patient/peptide/HLA/features/label rows; conflicting identical-feature labels excluded as a group and counted',
 'overlap':'purge development sequences matching reserved peptides exactly, one edit or I/L-equivalence; purge fit against calibration; purge each fold train against validation',
 'calibration':'Platt scaling fitted on separate development patients only; unweighted C=1.0',
 'comparison':'selected model versus EL-only model and previously frozen composition baseline; no automatic promotion',
 'uncertainty':'500 paired patient bootstrap replicates, seed9023',
 'scope':'provisional patient-linked CD8 assay generalization; source selection and unresolved study/donor aliases limit independence; no clinical or canine validation',
 'version_context':'provider environment pins feature-generation dependencies; this new model is fit in the separately recorded local runtime, not presented as a NeoGuider reproduction'}


def fingerprint():
    import g2t.provider_review.review as provider
    import g2t.research.overlap as overlap
    return digest({'script':file_hash(__file__),'provider_adapter':file_hash(provider.__file__),
                   'overlap':file_hash(overlap.__file__),'xlsx_reader':file_hash('scripts/qualify_outreach_datasets.py')})


def number(value):
    try:
        result=float(value)
        return result if np.isfinite(result) and result>=0 else np.nan
    except (ValueError,TypeError):return np.nan


def inputs(peptide,wt,el,ba,tpm):
    ranks=[number(el),number(ba)]
    for value in ranks:
        if np.isfinite(value) and value>100:raise ValueError('percentile outside [0,100]')
    expression=number(tpm)
    valid_wt=isinstance(wt,str) and len(wt)==len(peptide) and not set(wt)-set(AA)
    return [np.log10(v+.001) if np.isfinite(v) else np.nan for v in ranks]+[
        np.log1p(expression) if np.isfinite(expression) else np.nan,float(len(peptide)),
        sum(a in 'AVILMFWYC' for a in peptide)/len(peptide),
        sum(a!=b for a,b in zip(peptide,wt))/len(peptide) if valid_wt else np.nan]


def purge(rows,reference):
    index=SequenceIndex([{'peptide':p} for p in sorted({r['peptide'] for r in reference})])
    kept=[];excluded=0
    for r in rows:
        if any(index.matches(r['peptide']).values()):excluded+=1
        else:kept.append(r)
    return kept,excluded


def expand(x,kind):
    if kind=='el_only_lr':return x[:,:1]
    if kind=='bio_lr':return x
    if kind!='bio_spline_lr':raise ValueError('unreviewed model kind')
    return np.column_stack([x]+[np.maximum(0,x[:,i]-k) for i in [0,1] for k in [-2,-1,0,1]]
                           +[np.maximum(0,x[:,2]-k) for k in [0,2,4,6]])


def matrix(rows,artifact=None,kind=None):
    if any(r.get('species')!='human' for r in rows):raise ValueError('assay-ranker-v03 is human-only')
    x=np.asarray([r['x'] for r in rows],dtype=float)
    missing=np.isnan(x).astype(float)
    if artifact is None:
        medians=[]
        for col in x.T:medians.append(float(np.median(col[np.isfinite(col)])) if np.isfinite(col).any() else 0.)
    else:medians=artifact['medians'];kind=artifact['kind']
    imputed=np.where(np.isnan(x),medians,x);base=expand(imputed,kind)
    extra=missing[:,:1] if kind=='el_only_lr' else missing
    return np.column_stack([base,extra]),medians


def fit(rows,kind):
    import warnings
    from sklearn.exceptions import ConvergenceWarning
    x,medians=matrix(rows,kind=kind);mean=x.mean(axis=0);scale=x.std(axis=0);scale[scale<1e-14]=1
    y=np.asarray([r['label'] for r in rows],dtype=int)
    if len(set(y))!=2:raise ValueError('training fold lacks a class')
    model=LogisticRegression(C=.1,max_iter=2000,tol=1e-5,random_state=9023)
    with warnings.catch_warnings():
        warnings.simplefilter('error',ConvergenceWarning);model.fit((x-mean)/scale,y)
    artifact={'kind':kind,'species':'human','endpoint':'t_cell_recognition','medians':medians,'mean':mean.tolist(),'scale':scale.tolist(),
              'coef':model.coef_[0].tolist(),'intercept':float(model.intercept_[0]),
              'training_rows':len(rows),'training_positives':int(y.sum())}
    if not np.allclose(predict(artifact,rows),model.predict_proba((x-mean)/scale)[:,1],rtol=0,atol=1e-12):
        raise ValueError('numeric LR export differs from sklearn')
    return artifact


def predict(artifact,rows):
    x,_=matrix(rows,artifact=artifact)
    return expit(((x-artifact['mean'])/artifact['scale'])@np.asarray(artifact['coef'])+artifact['intercept']).tolist()


def platt(model,rows):
    p=np.clip(predict(model,rows),1e-10,1-1e-10);y=[r['label'] for r in rows]
    if len(set(y))!=2:raise ValueError('calibration patients lack a class')
    fitted=LogisticRegression(C=1,max_iter=2000).fit(np.log(p/(1-p)).reshape(-1,1),y)
    return {'slope':float(fitted.coef_[0,0]),'intercept':float(fitted.intercept_[0])}


def apply_calibration(p,cal):
    p=np.clip(p,1e-10,1-1e-10)
    return expit(np.log(p/(1-p))*cal['slope']+cal['intercept']).tolist()


def macro_ap(rows,p):
    groups=defaultdict(list)
    for r,s in zip(rows,p):groups[r['patient']].append((r['label'],s))
    values=[float(average_precision_score([a for a,b in v],[b for a,b in v])) for v in groups.values() if any(a for a,b in v)]
    return float(np.mean(values)) if values else None


def freeze(archive,output):
    import sklearn,scipy
    output=Path(output)
    if output.exists() and any(output.iterdir()):raise ValueError('use an empty run directory')
    output.mkdir(parents=True,exist_ok=True)
    reserve=json.loads(RESERVE.read_text());feature_doc=json.loads(FEATURES.read_text())
    if feature_doc['source_sha256']!=file_hash(TEST_XLSX):raise ValueError('reserved source changed')
    target=[]
    for r in feature_doc['records']:
        if r['patient_id'] not in reserve['candidate_patients']:continue
        if r['label'] is not None or r['qc_flags']:raise ValueError('reserved inventory is not feature-only/eligible')
        target.append({**r,'patient':r['patient_id'],'molecule':r['hla_allele'],
            'x':inputs(r['peptide'],r['wild_type'],r['presentation_rank_raw'],r['binding_rank_raw'],r['expression_tpm_raw'])})
    if len(target)!=reserve['candidate_rows']:raise ValueError('reserved cohort size changed')
    write_new(output/'plan.json',{**PLAN,'code_hash':fingerprint(),'created_utc':datetime.now(timezone.utc).isoformat(),
        'archive_sha256':ARCHIVE_SHA,'environment_sha256':ENV_SHA,'reserve_plan_sha256':file_hash(RESERVE),
        'test_source_sha256':file_hash(TEST_XLSX),'feature_inventory_sha256':file_hash(FEATURES),
        'runtime':{'numpy':np.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__}})
    members=[m for m in inventory(archive) if m['cohort']=='Muller-NCI-train'];groups=defaultdict(list);unknown=0;unsupported=Counter()
    for spec,line,raw in source_rows(archive,members):
        label=response(raw['VALIDATED'])
        if label is None:unknown+=1;continue
        row=feature_row(spec,line,raw)
        if not row['eligible']:
            unsupported['positive' if label else 'negative']+=1;continue
        row['label']=label;row['x']=inputs(row['peptide'],row['wild_type'],row['rank_el'],row['rank_ba'],raw['Quantification'])
        signature=tuple(None if np.isnan(v) else v for v in row['x'])
        groups[(row['patient'],row['peptide'],row['molecule'],signature)].append(row)
    rows=[];duplicates=0;conflicts=0
    for values in groups.values():
        if len({r['label'] for r in values})>1:conflicts+=len(values)
        else:rows.append(values[0]);duplicates+=len(values)-1
    del groups
    rows,test_purged=purge(rows,target)
    patients=sorted({r['patient'] for r in rows},key=lambda p:hashlib.sha256(('9023:'+p).encode()).hexdigest())
    ncal=max(5,len(patients)//5);cal_ids=set(patients[:ncal]);fit_ids=set(patients[ncal:])
    calibration=[r for r in rows if r['patient'] in cal_ids];fitting=[r for r in rows if r['patient'] in fit_ids]
    fitting,cal_purged=purge(fitting,calibration)
    write_new(output/'split_audit.json',{'unknown_training_rows_excluded':unknown,'unsupported_known_training_rows':dict(unsupported),
        'exact_feature_duplicates_collapsed':duplicates,'conflicting_rows_excluded':conflicts,
        'training_rows_purged_against_confirmation':test_purged,'fit_rows_purged_against_calibration':cal_purged,
        'fit_patients':sorted(fit_ids),'calibration_patients':sorted(cal_ids),
        'fit_rows':len(fitting),'calibration_rows':len(calibration),'fit_positives':sum(r['label'] for r in fitting),
        'calibration_positives':sum(r['label'] for r in calibration)})
    cv_scores={kind:np.zeros(len(fitting)) for kind in KINDS};folds=[]
    splitter=GroupKFold(n_splits=5)
    for fold,(ti,vi) in enumerate(splitter.split(np.zeros(len(fitting)),groups=[r['patient'] for r in fitting])):
        fit_rows=[fitting[i] for i in ti];valid=[fitting[i] for i in vi];fit_rows,purged=purge(fit_rows,valid)
        folds.append({'fold':fold,'training_patients':sorted({r['patient'] for r in fit_rows}),
                      'validation_patients':sorted({r['patient'] for r in valid}),'sequence_purged':purged})
        for kind in KINDS:cv_scores[kind][vi]=predict(fit(fit_rows,kind),valid)
        print(f'Completed NCI development fold {fold+1}/5',flush=True)
    cv={kind:{'macro_patient_ap':macro_ap(fitting,p),'pooled':metrics([{**r,'score':float(v)} for r,v in zip(fitting,p)])}
        for kind,p in cv_scores.items()}
    selected=max(KINDS,key=lambda k:cv[k]['macro_patient_ap'])
    write_new(output/'development_cv.json',{'selected':selected,'candidates':cv,'folds':folds,
              'warning':'selected CV performance is optimistic; confirmation labels were not used'})
    exported={};scores={}
    for name,kind in [('el_baseline','el_only_lr'),('selected',selected)]:
        model=fit(fitting,kind);cal=platt(model,calibration);p=predict(model,target)
        exported[name]={'model':model,'calibration':cal};scores[name]={'raw':p,'calibrated':apply_calibration(p,cal)}
    from g2t.provider_review.review import load_frozen_model
    from g2t.cohort_validation.models import predict as old_predict
    old,old_hash,_=load_frozen_model()
    scores['old_composition']={'raw':old_predict(old['model'],[{**r,'species':'human','endpoint':'t_cell_recognition','unit':'peptide_hla'} for r in target])}
    write_new(output/'models.json',exported)
    # Store NaN input features as null JSON; inference restores missing values.
    target=[{**r,'x':[None if np.isnan(x) else x for x in r['x']]} for r in target]
    write_new(output/'predictions.json',{'rows':target,'scores':scores,'model_digest':digest(exported),'old_model_sha256':old_hash})
    names=['plan.json','split_audit.json','development_cv.json','models.json','predictions.json']
    write_new(output/'freeze.json',{'code_hash':fingerprint(),'files':{n:file_hash(output/n) for n in names},
        'test_source_sha256':file_hash(TEST_XLSX),'created_utc':datetime.now(timezone.utc).isoformat()})
    return {'selected':selected,'development_macro_ap':{k:v['macro_patient_ap'] for k,v in cv.items()},'confirmation_rows':len(target)}


def evaluate(output):
    output=Path(output);frozen=json.loads((output/'freeze.json').read_text())
    if frozen['code_hash']!=fingerprint() or frozen['test_source_sha256']!=file_hash(TEST_XLSX):raise ValueError('source/code changed')
    for name,sha in frozen['files'].items():
        if file_hash(output/name)!=sha:raise ValueError('frozen artifact changed')
    saved=json.loads((output/'predictions.json').read_text());exported=json.loads((output/'models.json').read_text())
    if saved['model_digest']!=digest(exported):raise ValueError('model export mismatch')
    for name,bundle in exported.items():
        p=predict(bundle['model'],saved['rows'])
        if not np.allclose(p,saved['scores'][name]['raw'],atol=1e-12,rtol=0):raise ValueError('prediction replay failed')
    write_new(output/'outcome_access.json',{'created_utc':datetime.now(timezone.utc).isoformat(),
        'freeze_sha256':file_hash(output/'freeze.json'),'scope':'begin reserved-patient local response-label join'})
    from qualify_outreach_datasets import read_sheet
    source_rows,_=read_sheet(TEST_XLSX);source=dict(source_rows);joined=[]
    for r in saved['rows']:
        cells=source[r['source_row']]
        if (cells['A'],cells['J'],cells['K'])!=(r['patient'],r['peptide'],r['molecule']):raise ValueError('assay identity mismatch')
        code=cells.get('L')
        if code not in {'YES','NO','',None,'NA'}:raise ValueError('unreviewed response category')
        label=True if code=='YES' else False if code=='NO' else None
        joined.append({**r,'label':label})
    reports={}
    for name,score_types in saved['scores'].items():
        reports[name]={key:metrics([{**r,'score':v} for r,v in zip(joined,p)]) for key,p in score_types.items()}
        known=[i for i,r in enumerate(joined) if r['label'] is not None]
        reports[name]['macro_patient_ap']=macro_ap([joined[i] for i in known],[score_types['raw'][i] for i in known])
    groups=defaultdict(list)
    for i,r in enumerate(joined):
        if r['label'] is not None:groups[r['patient']].append(i)
    from sklearn.metrics import roc_auc_score
    rng=np.random.default_rng(9023);buckets=list(groups.values());ci=defaultdict(list)
    for _ in range(500):
        idx=[i for j in rng.integers(0,len(buckets),len(buckets)) for i in buckets[j]];y=[joined[i]['label'] for i in idx]
        if len(set(y))<2:continue
        aucs={name:float(roc_auc_score(y,[saved['scores'][name]['raw'][i] for i in idx])) for name in saved['scores']}
        ci['selected_auroc'].append(aucs['selected'])
        for other in ['el_baseline','old_composition']:ci['selected_minus_'+other].append(aucs['selected']-aucs[other])
    result={'reports':reports,'patients':len(groups),'source_rows':len(joined),
        'patient_bootstrap':{'replicates':500,'seed':9023,'intervals_95':{k:np.quantile(v,[.025,.975]).tolist() if v else None for k,v in ci.items()}},
        'scope':'provisional patient-linked conditional CD8 recognition assessment; source preselection, assay context and unresolved donor aliases remain limitations',
        'test_used_for_model_selection':False,'clinical_validation':False,'canine_validation':False,
        'no_further_confirmation_reuse':'These reserved outcomes are now inspected; future tuning requires a new untouched confirmation cohort.'}
    write_new(output/'joined_outcomes.json',{'rows':joined})
    write_new(output/'evaluation.json',result)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='phase',required=True)
    q=sub.add_parser('freeze');q.add_argument('archive',type=Path);q.add_argument('output',type=Path)
    q=sub.add_parser('evaluate');q.add_argument('output',type=Path)
    a=p.parse_args();r=freeze(a.archive,a.output) if a.phase=='freeze' else evaluate(a.output)
    print(json.dumps(r,indent=2,allow_nan=False))


if __name__=='__main__':main()
