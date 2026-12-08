"""Local numeric cache and forensic audit; supplied files are never executed."""
from collections import Counter,defaultdict
import gzip,json,os,sys
from pathlib import Path
import numpy as np
from scipy.special import expit

import train_assay_ranker as old
from g2t.independent.core import file_hash,write_new
from g2t.provider_review.review import inventory,source_rows,response,feature_row

OUT=Path('outputs/assay_development_v04_20261123')
CACHE=Path('work/assay_development_v04_20261123')
ARCHIVE=Path(os.environ.get('G2T_PROVIDER_ARCHIVE', 'work/provider_archive.zip'))
FEATURES=['log10_EL_rank','log10_BA_rank','log1p_expression_TPM','length','hydrophobic_fraction','mutant_WT_difference_fraction']

def load(name):
    with gzip.open(CACHE/(name+'.json.gz'),'rt') as f:return json.load(f)

def prepare():
    OUT.mkdir(exist_ok=True);CACHE.mkdir(exist_ok=True)
    groups=defaultdict(list);counts=defaultdict(Counter);expressions=defaultdict(Counter)
    for spec,line,raw in source_rows(ARCHIVE,inventory(ARCHIVE)):
        cohort=spec['cohort'];label=response(raw['VALIDATED'])
        if label is None:counts[cohort]['unknown']+=1;continue
        r=feature_row(spec,line,raw)
        if not r['eligible']:counts[cohort]['unsupported_positive' if label else 'unsupported_negative']+=1;continue
        r['label']=label;r['x']=old.inputs(r['peptide'],r['wild_type'],r['rank_el'],r['rank_ba'],raw['Quantification'])
        r['x']=[None if np.isnan(v) else float(v) for v in r['x']]
        r['quant_with_tpm']=raw['Quant_with_TPM'];r['expression_raw']=raw['Quantification']
        expressions[cohort]['quant_with_tpm_'+str(raw['Quant_with_TPM'])]+=1
        groups[cohort].append(r)
    for cohort,rows in groups.items():
        with (CACHE/(cohort+'.json.gz')).open('xb') as binary:
            with gzip.GzipFile(fileobj=binary,mode='wb',mtime=0) as comp:
                comp.write(json.dumps(rows,separators=(',',':'),allow_nan=False).encode())
        print(cohort,len(rows),sum(r['label'] for r in rows),flush=True)
    write_new(OUT/'cache_manifest.json',{'archive_sha256':file_hash(ARCHIVE),
        'script_sha256':file_hash(__file__),'files':{p.name:file_hash(p) for p in CACHE.glob('*.json.gz')},
        'excluded':{k:dict(v) for k,v in counts.items()},'expression_unit_metadata':{k:dict(v) for k,v in expressions.items()},
        'scope':'Local provider data cache, not for redistribution. All cohorts previously inspected.'})

def training():
    groups=defaultdict(list)
    for r in load('Muller-NCI-train'):
        groups[(r['patient'],r['peptide'],r['molecule'],tuple(r['x']))].append(r)
    rows=[values[0] for values in groups.values() if len({r['label'] for r in values})==1]
    split=json.loads(Path('outputs/assay_ranker_v03_20261123/split_audit.json').read_text())
    fit=[r for r in rows if r['patient'] in split['fit_patients']]
    cal=[r for r in rows if r['patient'] in split['calibration_patients']]
    fit,n=old.purge(fit,cal)
    assert (len(fit),len(cal),sum(r['label'] for r in fit),sum(r['label'] for r in cal),n)==(242422,49081,70,9,899)
    return fit,cal

def stats(rows,reference):
    x=np.asarray([r['x'] for r in rows],float);ref=np.asarray([r['x'] for r in reference],float)
    result={}
    for j,name in enumerate(FEATURES):
        v=x[:,j];q=np.nanquantile(ref[:,j],[0,.01,.5,.99,1]);finite=np.isfinite(v)
        result[name]={'missing':int((~finite).sum()),'quantiles_0_1_50_99_100':np.nanquantile(v,[0,.01,.5,.99,1]).tolist(),
           'outside_training_min_max':int(((v<q[0])|(v>q[4])).sum()),
           'outside_training_1_99_percentiles':int(((v<q[1])|(v>q[3])).sum()),
           'positive_median':float(np.nanmedian(v[[bool(r['label']) for r in rows]]))}
    return result

def evaluate(rows,p):
    from sklearn.metrics import roc_auc_score,average_precision_score,brier_score_loss
    y=np.asarray([r['label'] for r in rows],int);p=np.asarray(p)
    return {'rows':len(rows),'patients':len({r['patient'] for r in rows}),'positives':int(y.sum()),
        'prevalence':float(y.mean()),'auroc':float(roc_auc_score(y,p)),
        'average_precision':float(average_precision_score(y,p)),
        'brier':float(brier_score_loss(y,p)),'mean_score':float(p.mean())}

def audit():
    fitting,calibration=training()
    models=json.loads(Path('outputs/assay_ranker_v03_20261123/models.json').read_text())
    saved=json.loads(Path('outputs/assay_ranker_v03_20261123/predictions.json').read_text())
    joined=json.loads(Path('outputs/assay_ranker_v03_20261123/joined_outcomes.json').read_text())['rows']
    target=[{**r,'label':j['label']} for r,j in zip(saved['rows'],joined)]
    m=models['selected']['model'];x=np.asarray([r['x'] for r in target],float)
    fitx=np.asarray([r['x'] for r in fitting],float)
    lo,hi=np.nanquantile(fitx,[.01,.99],axis=0)
    base=old.predict(m,target);checks={}
    for j,name in enumerate(FEATURES):
        clipped=[{**r,'x':[float(np.clip(v,lo[k],hi[k])) if k==j and v is not None else v for k,v in enumerate(r['x'])]} for r in target]
        med=[{**r,'x':[m['medians'][k] if k==j else v for k,v in enumerate(r['x'])]} for r in target]
        checks[name]={'clip_training_1_99_diagnostic':evaluate(target,old.predict(m,clipped)),
                     'replace_with_training_median_diagnostic':evaluate(target,old.predict(m,med))}
    z,_=old.matrix(target,artifact=m);contributions=((z-m['mean'])/m['scale'])*m['coef']
    # Basis ownership: six raw inputs, 4 EL hinges, 4 BA hinges, 4 expression hinges, six missing indicators.
    ownership=[[0,6,7,8,9,18],[1,10,11,12,13,19],[2,14,15,16,17,20],[3,21],[4,22],[5,23]]
    per_patient=[]
    for patient in sorted({r['patient'] for r in target}):
        idx=[i for i,r in enumerate(target) if r['patient']==patient];rows=[target[i] for i in idx]
        vals=np.asarray(base)[idx];y=np.asarray([r['label'] for r in rows]);order=np.argsort(-vals,kind='stable')
        per_patient.append({'patient':patient,'rows':len(idx),'positives':int(y.sum()),'high_score_negatives_0_1':int(((vals>=.1)&~y).sum()),
            'positive_scores':vals[y].tolist(),'top10_known_hits':int(y[order[:10]].sum())})
    top=np.argsort(-np.asarray(base),kind='stable')[:20]
    result={'scope':'Post-failure diagnosis on inspected data; counterfactual feature changes do not establish biological causes or fresh validation.',
        'feature_statistics':{k:stats(v,fitting) for k,v in [('NCI_fit',fitting),('NCI_calibration',calibration),('inspected_reserved',target)]},
        'baseline':evaluate(target,base),'feature_perturbations_diagnostic_only':checks,
        'mean_logit_contribution_top20':{name:float(contributions[top][:,indices].sum(axis=1).mean()) for name,indices in zip(FEATURES,ownership)},
        'per_patient':per_patient,'source_expression_units':json.loads((OUT/'cache_manifest.json').read_text())['expression_unit_metadata'],
        'training_missing_indicators_zero_variance':np.where(np.std(np.isnan(fitx).astype(float),axis=0)==0)[0].tolist(),
        'old_input_scores_reproduced':bool(np.allclose(base,saved['scores']['selected']['raw'],rtol=0,atol=1e-12))}
    write_new(OUT/'failure_audit.json',result)
    print(json.dumps({'base':result['baseline'],'top20_contributions':result['mean_logit_contribution_top20'],
        'target_feature_stats':result['feature_statistics']['inspected_reserved'],
        'counterfactual_metrics':checks},indent=2),flush=True)

if __name__=='__main__':
    {'prepare':prepare,'audit':audit}[sys.argv[1]]()
