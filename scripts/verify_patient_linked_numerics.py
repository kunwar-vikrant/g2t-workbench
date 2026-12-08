"""Independent numeric replay and patient-split checks for real cohort data."""
import json
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import rankdata

from g2t.cohort_validation.data import training
from g2t.cohort_validation.experiment import fingerprint
from g2t.independent.core import code_hash,write_new

ROOT=Path('outputs/patient_linked_validation_20261123')
RUN=ROOT/'human_model_02'


def main():
    plan=json.loads((RUN/'plan.json').read_text());cv=json.loads((RUN/'development_cv.json').read_text())
    frozen=json.loads((RUN/'freeze.json').read_text());assert fingerprint()==frozen['code_hash']
    split=json.loads((RUN/'split_audit.json').read_text())
    fit=set(plan['fit_patients']);cal=set(plan['calibration_patients']);assert not fit&cal
    valid_patients=set()
    for fold in cv['fold_audit']:
        a,b=set(fold['training_patients']),set(fold['validation_patients'])
        assert not a&b and not (a|b)&cal;valid_patients|=b
    assert valid_patients==fit
    model_map=json.loads((RUN/'models.json').read_text())
    saved=json.loads((RUN/'predictions.json').read_text());rows=json.loads((RUN/'joined_outcomes.json').read_text())['rows']
    assert cv['selected']=='composition_lr','This checker intentionally covers the actually selected numeric model.'
    train={r['record_id']:r for r in training('work/independent_validation_20261123/improve_data.zip')}
    errors={}
    for name,bundle in model_map.items():
        model=bundle['model'];alleles=model['alleles']
        def vector(r):
            p=r['peptide'];h=r['molecule']
            return [len(p)]+[p.count(a)/len(p) for a in 'ACDEFGHIKLMNPQRSTVWY']+[int(h.startswith('HLA-'+a)) for a in 'ABC']+[int(h==a) for a in alleles]
        tx=np.asarray([vector(train[i]) for i in split['fit_records']]);scale=tx.std(axis=0);scale[scale<1e-14]=1
        assert np.allclose(tx.mean(axis=0),model['mean'],atol=1e-12,rtol=0)
        assert np.allclose(scale,model['scale'],atol=1e-12,rtol=0)
        x=np.asarray([vector(r) for r in rows]);p=expit(((x-model['mean'])/model['scale'])@np.asarray(model['coef'])+model['intercept'])
        error=float(np.max(np.abs(p-np.asarray(saved['scores'][name]['raw']))));assert error<=1e-12
        q=np.clip(p,1e-8,1-1e-8);c=bundle['calibration'];pc=expit(np.log(q/(1-q))*c['slope']+c['intercept'])
        assert np.allclose(pc,saved['scores'][name]['calibrated'],rtol=0,atol=1e-12)
        errors[name]=error
    evaluation=json.loads((RUN/'evaluation.json').read_text());checked={}
    for cohort,r in evaluation['reports'].items():
        idx=[i for i,x in enumerate(rows) if x['cohort']==cohort and x['label'] is not None]
        y=np.asarray([rows[i]['label'] for i in idx],dtype=int);p=np.asarray([saved['scores']['selected']['raw'][i] for i in idx])
        npos=int(y.sum());nneg=len(y)-npos
        auc=float((rankdata(p)[y==1].sum()-npos*(npos+1)/2)/(npos*nneg))
        order=np.argsort(-p,kind='stable');ys=y[order];ps=p[order];ends=np.r_[np.flatnonzero(ps[:-1]!=ps[1:]),len(ps)-1]
        tp=np.cumsum(ys)[ends];ap=float(np.sum(np.diff(np.r_[0,tp/npos])*(tp/(ends+1))))
        brier=float(np.mean((y-p)**2));reference={'auroc':auc,'average_precision':ap,'brier':brier}
        for key,value in reference.items():assert abs(value-r['models']['selected']['raw'][key])<=1e-12
        checked[cohort]=reference
    original=json.loads(Path('outputs/independent_validation_20261123/human_peptide_01/freeze.json').read_text())
    assert original['code_hash']==code_hash()
    result={'checks_passed':True,'fit_calibration_patients_disjoint':True,'all_cv_patient_folds_disjoint':True,
        'actual_selected_model':cv['selected'],'manual_prediction_error':errors,
        'preprocessing_recomputed_from_fit_source_rows':True,'calibration_equation_checked':True,
        'independent_rank_sum_auc_tie_aware_ap_and_brier':checked,'previous_peptide_code_fingerprint_unchanged':True,
        'scope':'numerical and software checks only; these do not establish biological accuracy'}
    write_new(ROOT/'numeric_verification.json',result);print(json.dumps(result,indent=2))


if __name__=='__main__':main()
