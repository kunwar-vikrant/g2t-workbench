"""Independent source-column, numeric-equation and assay-metric verification."""
import hashlib
import json
import gzip
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import rankdata
import openpyxl

from g2t.independent.core import file_hash,write_new
from g2t.provider_review.review import fingerprint

ROOT=Path('outputs/provider_review_20261123')
NEW=Path('outputs/assay_ranker_v03_20261123')


def manual_metrics(y,p):
    y=np.asarray(y,dtype=int);p=np.asarray(p,dtype=float);positive=int(y.sum());negative=len(y)-positive
    auc=float((rankdata(p)[y==1].sum()-positive*(positive+1)/2)/(positive*negative)) if positive and negative else None
    order=np.argsort(-p,kind='stable');ys=y[order];ps=p[order]
    ends=np.r_[np.flatnonzero(ps[:-1]!=ps[1:]),len(ps)-1];tp=np.cumsum(ys)[ends]
    ap=float(np.sum(np.diff(np.r_[0,tp/positive])*(tp/(ends+1)))) if positive and negative else None
    return {'auroc':auc,'average_precision':ap,'brier':float(np.mean((y-p)**2))}


def main():
    frozen=json.loads((ROOT/'freeze.json').read_text());assert frozen['code_hash']==fingerprint()
    for name,expected in frozen['files'].items():assert file_hash(ROOT/name)==expected
    old=json.loads(Path('outputs/patient_linked_validation_20261123/human_model_02/models.json').read_text())['selected']
    m=old['model'];aa='ACDEFGHIKLMNPQRSTVWY';max_error=0.;checked=0
    with gzip.open(ROOT/'predictions.jsonl.gz','rt') as stream:
        for line in stream:
            r=json.loads(line)
            if r['score'] is None:continue
            p=r['peptide'];h=r['molecule']
            x=np.asarray([len(p)]+[p.count(a)/len(p) for a in aa]+[int(h.startswith('HLA-'+a)) for a in 'ABC']+[int(h==a) for a in m['alleles']])
            expected=float(expit(np.dot((x-m['mean'])/m['scale'],m['coef'])+m['intercept']))
            max_error=max(max_error,abs(expected-r['score']));checked+=1
    assert max_error<=1e-12
    eval_old=json.loads((ROOT/'evaluation.json').read_text());known=json.loads((ROOT/'assayed_predictions.json').read_text())['rows']
    old_metrics=manual_metrics([r['label'] for r in known],[r['score'] for r in known])
    for k,v in old_metrics.items():assert abs(v-eval_old['raw_score_metrics'][k])<=1e-12
    saved=json.loads((NEW/'predictions.json').read_text());models=json.loads((NEW/'models.json').read_text())
    neweval=json.loads((NEW/'evaluation.json').read_text());joined=json.loads((NEW/'joined_outcomes.json').read_text())['rows']
    indices={r['source_row']:i for i,r in enumerate(saved['rows'])};original={}
    w=openpyxl.load_workbook('work/research_outreach_20261123/ketelaars_supplementary_tables.xlsx',read_only=True,data_only=True)
    sheet=w.worksheets[0];sheet.reset_dimensions()
    for line,row in enumerate(sheet.iter_rows(values_only=True),1):
        if line not in indices:continue
        i=indices[line];r=saved['rows'][i]
        assert (row[0],row[9],row[10])==(r['patient'],r['peptide'],r['molecule'])
        original[line]=row
        values=[]
        for v in [row[16],row[13]]:
            values.append(np.log10(float(v)+.001) if v is not None and str(v) not in {'NA','nan',''} else np.nan)
        values.append(np.log1p(float(row[14])) if row[14] is not None and str(row[14]) not in {'NA','nan',''} else np.nan)
        p=row[9];wt=row[8]
        values += [float(len(p)),sum(a in 'AVILMFWYC' for a in p)/len(p),
                   sum(a!=b for a,b in zip(p,wt))/len(p) if isinstance(wt,str) and len(wt)==len(p) and not set(wt)-set(aa) else np.nan]
        assert np.allclose(values,np.asarray(r['x'],dtype=float),rtol=0,atol=1e-12,equal_nan=True)
        assert row[11] in {'YES','NO'} and joined[i]['label']==(row[11]=='YES')
    assert len(original)==len(indices)
    new_errors={};metric_checks={}
    for name,bundle in models.items():
        a=bundle['model'];x=np.asarray([r['x'] for r in saved['rows']],dtype=float);missing=np.isnan(x).astype(float)
        x=np.where(np.isnan(x),a['medians'],x)
        if a['kind']=='el_only_lr':x=np.column_stack([x[:,:1],missing[:,:1]])
        elif a['kind']=='bio_lr':x=np.column_stack([x,missing])
        elif a['kind']=='bio_spline_lr':
            x=np.column_stack([x]+[np.maximum(0,x[:,i]-k) for i in [0,1] for k in [-2,-1,0,1]]+
                              [np.maximum(0,x[:,2]-k) for k in [0,2,4,6]]+[missing])
        else:raise ValueError('unreviewed export kind')
        p=expit(((x-a['mean'])/a['scale'])@np.asarray(a['coef'])+a['intercept'])
        error=float(np.max(np.abs(p-saved['scores'][name]['raw'])));assert error<=1e-12;new_errors[name]=error
        q=np.clip(p,1e-10,1-1e-10);c=bundle['calibration'];pc=expit(np.log(q/(1-q))*c['slope']+c['intercept'])
        assert np.allclose(pc,saved['scores'][name]['calibrated'],rtol=0,atol=1e-12)
        result=manual_metrics([r['label'] for r in joined],p);metric_checks[name]=result
        for key,value in result.items():assert abs(value-neweval['reports'][name]['raw'][key])<=1e-12
    split=json.loads((NEW/'split_audit.json').read_text());fit=set(split['fit_patients']);cal=set(split['calibration_patients']);assert not fit&cal
    cv=json.loads((NEW/'development_cv.json').read_text())
    for fold in cv['folds']:
        assert not set(fold['training_patients'])&set(fold['validation_patients'])
        assert not (set(fold['training_patients'])|set(fold['validation_patients']))&cal
    catalog=json.loads((ROOT/'complete_archive_catalog.json').read_text())
    result={'checks_passed':True,'full_panel_scored_rows_independently_replayed':checked,
        'full_panel_max_numeric_error':max_error,'full_panel_metrics_independently_recomputed':old_metrics,
        'confirmation_source_columns_checked_with_independent_xlsx_reader':len(original),
        'new_numeric_export_errors':new_errors,'new_metrics_independently_recomputed':metric_checks,
        'fit_calibration_and_cv_patient_groups_disjoint':True,
        'received_archive_total_data_rows':sum(c['rows'] for c in catalog['cohorts'].values()),
        'scope':'source/numeric/software verification; not proof of clinical benefit or complete upstream model lineage'}
    write_new(ROOT/'numeric_verification.json',result);print(json.dumps(result,indent=2))


if __name__=='__main__':main()
