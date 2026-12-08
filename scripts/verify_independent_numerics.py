"""Rebuild real peptide scores and metrics without experiment feature/metric code."""
import csv
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.special import expit
from scipy.stats import rankdata

ROOT=Path('outputs/independent_validation_20261123')


def main():
    base=ROOT/'human_peptide_01'
    model=json.loads((base/'model.json').read_text())
    predictions=json.loads((base/'predictions.json').read_text())['rows']
    evaluation=json.loads((base/'evaluation.json').read_text())
    with zipfile.ZipFile('work/independent_validation_20261123/improve_data.zip') as archive:
        training=list(csv.DictReader(io.TextIOWrapper(archive.open('data/01_data/01_Validated_neoepitopes.txt')),delimiter='\t'))
        raw=list(csv.reader(io.TextIOWrapper(archive.open('data/01_data/01_cedar_benchmark_neoepitopes.tsv')),delimiter='\t'))
        features=list(csv.DictReader(io.TextIOWrapper(archive.open('data/02_feature_data/02_Benchmark_neoepitopes_calculated_features.tsv')),delimiter='\t'))
    assert raw[0][:4]==['HLA_allele','Norm_peptide','Mut_peptide','response']
    source={f'cedar-{i:06d}':r for i,r in enumerate(raw[1:],2)}
    train_source={f'improve-{i:06d}':r for i,r in enumerate(training,2)}
    aa='ACDEFGHIKLMNPQRSTVWY'
    def hla(s):
        s=s.replace('*','')
        return s[:5]+'*'+s[5:]
    def vector(pep,molecule):
        return [len(pep)]+[pep.count(a)/len(pep) for a in aa]+[int(molecule[4]==a) for a in 'ABC']+[int(molecule==a) for a in model['alleles']]
    tx=np.asarray([vector(train_source[k]['Mut_peptide'],hla(train_source[k]['HLA_allele'])) for k in model['training_record_ids']])
    expected_scale=tx.std(axis=0);expected_scale[expected_scale<1e-14]=1
    assert np.allclose(tx.mean(axis=0),model['mean'],atol=1e-12,rtol=0)
    assert np.allclose(expected_scale,model['scale'],atol=1e-12,rtol=0)
    x=[]; y=[]
    for r in predictions:
        original=source[r['record_id']]
        assert len(original)==8 and original[0].isdigit()
        assert original[1]==r['molecule'].replace('*','') and original[3]==r['peptide']
        assert original[4] in {'0','1'}
        y.append(int(original[4]));x.append(vector(original[3],hla(original[1])))
    assert len(predictions)==len(source)==len(features)
    for r,f in zip(predictions,features):
        assert r['peptide']==f['Mut_peptide'] and r['molecule']==hla(f['HLA_allele'])
        assert source[r['record_id']][4]==f['response']
        assert r['primary']==(float(f['RankEL_4.1'])<2)
    computed=expit(((np.asarray(x)-model['mean'])/model['scale']) @ np.asarray(model['coef'])+model['intercept'])
    saved=np.asarray([r['score'] for r in predictions]); y=np.asarray(y)
    error=float(np.max(np.abs(computed-saved)));assert error<=1e-12
    checks={}
    for name,mask in [('primary_rank_el_lt_2',np.asarray([r['primary'] for r in predictions])),('all_archive_rows',np.ones(len(y),dtype=bool))]:
        a,b=y[mask],saved[mask];positive=int(a.sum());negative=len(a)-positive
        auc=float((rankdata(b)[a==1].sum()-positive*(positive+1)/2)/(positive*negative))
        order=np.argsort(-b,kind='stable'); sy=a[order];sb=b[order]
        ends=np.r_[np.flatnonzero(sb[:-1]!=sb[1:]),len(sb)-1]
        tp=np.cumsum(sy)[ends];recall=tp/positive;precision=tp/(ends+1)
        ap=float(np.sum(np.diff(np.r_[0,recall])*precision))
        reference={'auroc':auc,'average_precision':ap,'brier':float(np.mean((a-b)**2))}
        for k,v in reference.items():assert abs(v-evaluation['reports'][name]['model'][k])<=1e-12
        checks[name]=reference
    result={'checks_passed':True,'manual_equation_max_absolute_error':error,
            'training_preprocessing_rebuilt_from_source':True,'raw_and_feature_table_outcomes_agree':True,
            'source_row_and_hla_join_checked':True,'independent_rank_sum_and_tie_aware_ap':checks,
            'scope':'Numerical implementation checks only; not independent biological confirmation.'}
    with (ROOT/'numeric_verification.json').open('x') as stream:json.dump(result,stream,indent=2,allow_nan=False)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
