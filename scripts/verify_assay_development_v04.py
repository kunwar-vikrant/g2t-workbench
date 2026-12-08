"""Independent numeric equations, score metrics and recorded split verification."""
from collections import defaultdict
import gzip,json
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import rankdata
import develop_assay_ranker_v04 as run
import prepare_assay_development as data
from g2t.independent.core import file_hash,write_new

OUT=data.OUT

def manual_metrics(rows,p):
    y=np.asarray([r['label'] for r in rows],int);p=np.asarray(p);pos=int(y.sum());neg=len(y)-pos
    auc=(rankdata(p)[y==1].sum()-pos*(pos+1)/2)/(pos*neg) if pos and neg else None
    order=np.argsort(-p,kind='stable');ys=y[order];ps=p[order]
    ends=np.r_[np.flatnonzero(ps[:-1]!=ps[1:]),len(ps)-1];tp=np.cumsum(ys)[ends]
    ap=np.sum(np.diff(np.r_[0,tp/pos])*(tp/(ends+1))) if pos else None
    result={'auroc':float(auc) if auc is not None else None,'average_precision':float(ap) if ap is not None else None,
        'brier':float(np.mean((y-p)**2))}
    groups=defaultdict(list)
    for r,s in zip(rows,p):groups[r['patient']].append((r,s))
    patient_aps=[]
    for items in groups.values():
        if not any(r['label'] for r,s in items):continue
        # Independently compute grouped AP without calling the production metrics.
        yy=np.asarray([r['label'] for r,s in items],int);ss=np.asarray([s for r,s in items])
        ix=np.argsort(-ss,kind='stable');yy=yy[ix];ss=ss[ix]
        e=np.r_[np.flatnonzero(ss[:-1]!=ss[1:]),len(ss)-1];t=np.cumsum(yy)[e]
        patient_aps.append(float(np.sum(np.diff(np.r_[0,t/yy.sum()])*t/(e+1))))
    result['macro_patient_ap']=float(np.mean(patient_aps))
    return result

def manual_predict(bundle,rows):
    m=bundle['model'];x=np.asarray([r['x'] for r in rows],float)
    if m['kind']=='legacy_el_only':
        a=m['model'];missing=np.isnan(x[:,:1]).astype(float)
        x=np.where(np.isnan(x),a['medians'],x);z=np.column_stack([x[:,:1],missing])
        p=expit(((z-a['mean'])/a['scale'])@np.asarray(a['coef'])+a['intercept'])
    elif m['kind']=='bounded_monotone_lr':
        x=x[:,m['indices']];mask=np.isnan(x).astype(float)
        x=np.where(np.isnan(x),m['medians'],x);x=np.minimum(np.maximum(x,m['lower']),m['upper'])
        z=np.column_stack([x,mask]);p=expit(((z-m['mean'])/m['scale'])@np.asarray(m['coef'])+m['intercept'])
    else:raise ValueError('unknown model kind')
    cal=bundle['calibration'];q=np.clip(p,1e-10,1-1e-10)
    return p,expit(np.log(q/(1-q))*cal['slope']+cal['intercept'])

def compare(result,saved):
    for key,value in result.items():
        if value is None:assert saved[key] is None
        else:assert abs(value-saved[key])<=1e-12,(key,value,saved[key])

def main():
    frozen=json.loads((OUT/'freeze.json').read_text());assert frozen['code_hash']==run.fingerprint()
    for n,h in frozen['files'].items():assert file_hash(OUT/n)==h
    fitting,calibration=data.training();fit_ids={r['patient'] for r in fitting};cal_ids={r['patient'] for r in calibration};assert not fit_ids&cal_ids
    seen=set();nested=json.loads((OUT/'nested_evaluation.json').read_text())
    for i in range(5):
        fold=json.loads((OUT/f'outer_fold_{i}.json').read_text());train=set(fold['training_patients']);valid=set(fold['validation_patients'])
        assert not train&valid and not (train|valid)&cal_ids and not seen&valid;seen|=valid
        for inner in fold['inner_folds']:
            a=set(inner['training_patients']);b=set(inner['validation_patients'])
            assert not a&b and (a|b)<=train and not (a|b)&valid
    assert seen==fit_ids
    with gzip.open(OUT/'nested_predictions.json.gz','rt') as f:saved=json.load(f)
    assert len(saved['rows'])==len(fitting)
    for key,stored in [('selected','selected_procedure'),('el_baseline','el_baseline')]:
        p=saved['scores'][key] if 'scores' in saved else saved[key]
        compare(manual_metrics(saved['rows'],p),nested[stored])
    bundles=json.loads((OUT/'models.json').read_text())
    # Verify preprocessing against the actual fitting rows, not secondary inputs.
    for bundle in bundles.values():
        a=bundle['model']
        if a['kind']!='bounded_monotone_lr':continue
        x=np.asarray([r['x'] for r in fitting],float)[:,a['indices']]
        med=np.nanmedian(x,axis=0);assert np.allclose(med,a['medians'],rtol=0,atol=1e-12)
        lower=[];upper=[]
        for j,index in enumerate(a['indices']):
            q=[0,1] if index in [0,1] else [.01,.99]
            lo,hi=np.nanquantile(x[:,j],q);lower.append(lo);upper.append(hi)
        assert np.allclose(lower,a['lower'],rtol=0,atol=1e-12) and np.allclose(upper,a['upper'],rtol=0,atol=1e-12)
        missing=np.isnan(x).astype(float);x=np.clip(np.where(np.isnan(x),med,x),lower,upper);z=np.column_stack([x,missing])
        mean=z.mean(axis=0);scale=z.std(axis=0);scale[scale<1e-14]=1
        assert np.allclose(mean,a['mean'],rtol=0,atol=1e-12) and np.allclose(scale,a['scale'],rtol=0,atol=1e-12)
    with gzip.open(OUT/'secondary_predictions.json.gz','rt') as f:panels=json.load(f)
    reports=json.loads((OUT/'secondary_evaluation.json').read_text())['cohorts'];errors={};checked=0
    for panel,saved in panels.items():
        cohort,scope=panel.split(':');rows=saved['rows'];checked+=len(rows)
        errors[panel]={}
        for name,bundle in bundles.items():
            p,c=manual_predict(bundle,rows)
            for kind,score in [('raw',p),('calibrated',c)]:
                error=float(np.max(np.abs(score-saved['scores'][name][kind])));assert error<=1e-12
                errors[panel][name+':'+kind]=error
                compare(manual_metrics(rows,score),reports[cohort]['reports'][scope][name][kind])
    previous=json.loads(Path('outputs/assay_ranker_v03_20261123/predictions.json').read_text())
    current=panels['former_reserved_12_patients:all_supported']
    assert [r['record_id'] for r in current['rows']]==[r['record_id'] for r in previous['rows']]
    baseline_error=float(np.max(np.abs(np.asarray(current['scores']['el_baseline']['raw'])-previous['scores']['el_baseline']['raw'])))
    assert baseline_error<=1e-10
    previous=json.loads(Path('outputs/assay_ranker_v03_20261123/predictions.json').read_text())
    target=panels['former_reserved_12_patients:all_supported']['scores']['el_baseline']['raw']
    assert np.allclose(target,previous['scores']['el_baseline']['raw'],rtol=0,atol=1e-12)
    result={'checks_passed':True,'final_code_and_frozen_files_unchanged':True,'outer_and_inner_patient_boundaries_verified':True,
        'NCI_calibration_patients_excluded_from_selection':True,'nested_rows_metrics_independently_checked':len(fitting),
        'secondary_rows_including_repeated_sensitivity_panels':checked,'numeric_export_max_errors':errors,
        'previous_binding_only_scores_reproduced':True,'previous_baseline_max_error':baseline_error,
        'final_preprocessing_independently_matched_to_fitting_rows':True,
        'scope':'numeric and recorded patient-split checks; outer-fold fits not independently retrained; no proof of clinical benefit or fresh external validation'}
    destination=OUT/'numeric_verification.json'
    if destination.exists():
        if json.loads(destination.read_text())!=result:raise ValueError('verification differs from the preserved receipt')
    else:write_new(destination,result)
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
