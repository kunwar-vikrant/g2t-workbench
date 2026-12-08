"""Nested patient CV on NCI only. Other cohorts are inspected secondary analyses."""
import argparse
from collections import defaultdict,Counter
from datetime import datetime,timezone
import gzip,json
from pathlib import Path
import numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.metrics import average_precision_score

import assay_ranker_v04_models as model
import prepare_assay_development as data
import train_assay_ranker as legacy
from g2t.independent.core import write_new,file_hash,digest

OUT=data.OUT
PLAN={'experiment':'assay-development-v04','species':'human','purpose':'failure analysis and simpler challengers; no fresh external confirmation',
    'development':'same 45 NCI fitting patients as v03; 11 NCI calibration patients never used for feature/model selection',
    'nested_cv':'5 outer patient-group folds, 3 inner patient-group folds; exact/one-edit/I-L sequence purging at every boundary',
    'candidates':model.SPECS,
    'constraints':'EL and BA nonincreasing log-rank effects; expression/mutation nondecreasing; training min/max rank bounds; training 1/99 percentile expression/mutation bounds; training-only medians/scales and missing indicators',
    'selection':'inner macro AP over positive patients; require improvement >0.005 over EL baseline and no decrease in macro positive-patient recall@10; else retain EL baseline; fixed candidate order resolves ties',
    'metrics':'nested out-of-fold pooled AUROC/AP/Brier plus macro AP over positive patients, recall@10 and precision@10; deterministic feature/identity hash tie breaks',
    'bootstrap':'1000 paired patient resamples of outer out-of-fold metrics; descriptive internal intervals, not external-validation guarantees',
    'calibration':'final model Platt scaling on the original 11 NCI calibration patients only; report raw and calibrated separately',
    'secondary':'HiTIDE, NCI-test, TESLA and former 12-patient reserve are all inspected data, used only after development freeze; no winner selection from these outcomes',
    'promotion':'none; report improvement only where supported, retain baseline fallback; original case scorer unchanged',
    'limitations':'prior development reuse, assay/candidate-selection shifts, scarce positives and unresolved donor/upstream-model aliases; no clinical or canine validation'}

def fingerprint():
    return digest({'runner':file_hash(__file__),'models':file_hash(model.__file__),'data':file_hash(data.__file__),
        'legacy':legacy.fingerprint()})

def scores(rows,p):
    result=data.evaluate(rows,p);groups=defaultdict(list)
    for r,s in zip(rows,p):groups[r['patient']].append((r,float(s)))
    patients=[]
    for patient,items in sorted(groups.items()):
        items.sort(key=lambda item:(-item[1],digest([item[0]['peptide'],item[0]['molecule'],item[0]['record_id']])))
        y=np.asarray([r['label'] for r,s in items],int);v=np.asarray([s for r,s in items]);n=int(y.sum())
        patients.append({'patient':patient,'rows':len(y),'positives':n,
            'ap':float(average_precision_score(y,v)) if n else None,
            'recall10':float(y[:10].sum()/n) if n else None,
            'precision10':float(y[:10].mean()),'hits10':int(y[:10].sum()),'brier_sum':float(((v-y)**2).sum())})
    positive=[p for p in patients if p['positives']]
    result.update(macro_patient_ap=float(np.mean([p['ap'] for p in positive])),
        macro_positive_patient_recall10=float(np.mean([p['recall10'] for p in positive])),
        macro_all_patient_precision10=float(np.mean([p['precision10'] for p in patients])),
        positive_patients=len(positive),per_patient=patients)
    return result

def split_indices(rows,n):
    return GroupKFold(n_splits=n).split(np.zeros(len(rows)),groups=[r['patient'] for r in rows])

def oof(rows,n,tag):
    predictions={s['name']:np.full(len(rows),np.nan) for s in model.SPECS};folds=[]
    for fold,(ti,vi) in enumerate(split_indices(rows,n)):
        fitting=[rows[i] for i in ti];valid=[rows[i] for i in vi];fitting,purged=legacy.purge(fitting,valid)
        train_ids=sorted({r['patient'] for r in fitting});valid_ids=sorted({r['patient'] for r in valid})
        assert not set(train_ids)&set(valid_ids)
        folds.append({'fold':fold,'training_patients':train_ids,'validation_patients':valid_ids,
            'sequence_purged_training_rows':purged,'training_rows':len(fitting),'validation_rows':len(valid)})
        for spec in model.SPECS:predictions[spec['name']][vi]=model.predict(model.fit(spec,fitting),valid)
        print(tag+f' fold {fold+1}/{n} finished',flush=True)
    assert all(np.isfinite(p).all() for p in predictions.values())
    reports={k:scores(rows,p) for k,p in predictions.items()}
    baseline=reports['el_baseline'];eligible=[s['name'] for s in model.SPECS if
        reports[s['name']]['macro_patient_ap']>baseline['macro_patient_ap']+.005 and
        reports[s['name']]['macro_positive_patient_recall10']>=baseline['macro_positive_patient_recall10']]
    winner=max(eligible,key=lambda k:reports[k]['macro_patient_ap']) if eligible else 'el_baseline'
    return winner,reports,folds

def paired_bootstrap(selected,baseline):
    a=selected['per_patient'];b=baseline['per_patient'];assert [r['patient'] for r in a]==[r['patient'] for r in b]
    rng=np.random.default_rng(904);values=defaultdict(list)
    for _ in range(1000):
        indices=rng.integers(0,len(a),len(a));pos=[i for i in indices if a[i]['positives']]
        if pos:
            values['macro_ap_difference'].append(float(np.mean([a[i]['ap']-b[i]['ap'] for i in pos])))
            values['macro_recall10_difference'].append(float(np.mean([a[i]['recall10']-b[i]['recall10'] for i in pos])))
        values['brier_difference'].append(sum(a[i]['brier_sum']-b[i]['brier_sum'] for i in indices)/sum(a[i]['rows'] for i in indices))
    return {'replicates':1000,'seed':904,'unit':'patient','difference':'selected procedure minus binding-only',
        'percentile_95':{k:np.quantile(v,[.025,.975]).tolist() for k,v in values.items()},
        'scope':'internal descriptive uncertainty conditional on prior development and this fold assignment'}

def develop():
    import sklearn,scipy
    if (OUT/'plan.json').exists():raise ValueError('do not overwrite the registered development run')
    manifest=json.loads((OUT/'cache_manifest.json').read_text())
    for name,sha in manifest['files'].items():
        if file_hash(data.CACHE/name)!=sha:raise ValueError('cached data changed')
    write_new(OUT/'plan.json',{**PLAN,'created_utc':datetime.now(timezone.utc).isoformat(),'code_hash':fingerprint(),
        'cache_manifest_sha256':file_hash(OUT/'cache_manifest.json'),
        'runtime':{'numpy':np.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__}})
    fitting,calibration=data.training();nested=np.full(len(fitting),np.nan);baseline=np.full(len(fitting),np.nan);outer=[]
    for fold,(ti,vi) in enumerate(split_indices(fitting,5)):
        train=[fitting[i] for i in ti];valid=[fitting[i] for i in vi];train,purged=legacy.purge(train,valid)
        winner,reports,inner=oof(train,3,f'outer{fold+1} inner')
        spec=next(s for s in model.SPECS if s['name']==winner)
        nested[vi]=model.predict(model.fit(spec,train),valid)
        baseline[vi]=model.predict(model.fit(model.SPECS[0],train),valid)
        train_ids=sorted({r['patient'] for r in train});valid_ids=sorted({r['patient'] for r in valid})
        assert not set(train_ids)&set(valid_ids)
        outer.append({'fold':fold,'training_patients':train_ids,'validation_patients':valid_ids,
            'sequence_purged_training_rows':purged,'chosen_by_inner_only':winner,'inner_folds':inner,
            'inner_reports':reports,'outer_selected':scores(valid,nested[vi]),'outer_baseline':scores(valid,baseline[vi])})
        write_new(OUT/f'outer_fold_{fold}.json',outer[-1]);print('Outer fold '+str(fold+1)+'/5 evaluated',flush=True)
    assert np.isfinite(nested).all() and np.isfinite(baseline).all()
    selected_report=scores(fitting,nested);base_report=scores(fitting,baseline)
    write_new(OUT/'nested_evaluation.json',{'selected_procedure':selected_report,'el_baseline':base_report,
        'paired_bootstrap':paired_bootstrap(selected_report,base_report),'selection_counts':dict(Counter(f['chosen_by_inner_only'] for f in outer)),
        'fresh_external_validation':False,'scope':'nested patient/sequence-separated internal development assessment'})
    with gzip.open(OUT/'nested_predictions.json.gz','wt') as f:json.dump({'rows':fitting,'selected':nested.tolist(),'el_baseline':baseline.tolist()},f,allow_nan=False)
    winner,reports,folds=oof(fitting,3,'final inner')
    write_new(OUT/'final_selection.json',{'selected':winner,'reports':reports,'folds':folds,
        'scope':'NCI-only final selection; do not confuse selection CV with nested performance'})
    exported={}
    for name,spec in [('selected',next(s for s in model.SPECS if s['name']==winner)),('el_baseline',model.SPECS[0])]:
        a=model.fit(spec,fitting);c=model.calibrate(a,calibration)
        exported[name]={'model':a,'calibration':c,'calibration_metrics':scores(calibration,model.calibrated(a,c,calibration))}
    write_new(OUT/'models.json',exported)
    names=['plan.json','cache_manifest.json','nested_evaluation.json','final_selection.json','models.json','nested_predictions.json.gz']+[f'outer_fold_{i}.json' for i in range(5)]
    write_new(OUT/'freeze.json',{'code_hash':fingerprint(),'files':{n:file_hash(OUT/n) for n in names},
        'status':'development frozen before secondary-cohort scoring; those outcomes were already inspected previously'})
    print(json.dumps({'nested_selected':{k:v for k,v in selected_report.items() if k!='per_patient'},
        'nested_baseline':{k:v for k,v in base_report.items() if k!='per_patient'},'final_selected':winner},indent=2))

def secondary():
    frozen=json.loads((OUT/'freeze.json').read_text());assert frozen['code_hash']==fingerprint()
    for n,h in frozen['files'].items():assert file_hash(OUT/n)==h
    fitting,calibration=data.training();bundles=json.loads((OUT/'models.json').read_text());reports={};all_predictions={}
    joined=json.loads(Path('outputs/assay_ranker_v03_20261123/joined_outcomes.json').read_text())['rows']
    cohorts={k:data.load(k) for k in ['Muller-HiTIDE-test','Muller-NCI-test','Muller-TESLA-test']}
    cohorts['former_reserved_12_patients']=joined
    for cohort,rows in cohorts.items():
        retained,excluded=legacy.purge(rows,fitting+calibration)
        contexts={}
        for scope,panel in [('all_supported',rows),('sequence_disjoint_sensitivity',retained)]:
            if not panel or len({r['label'] for r in panel})!=2:continue
            results={};predictions={}
            for name,bundle in bundles.items():
                raw=model.predict(bundle['model'],panel);cal=model.calibrated(bundle['model'],bundle['calibration'],panel)
                results[name]={'raw':scores(panel,raw),'calibrated':scores(panel,cal)}
                predictions[name]={'raw':raw.tolist(),'calibrated':cal.tolist()}
            contexts[scope]=results
            all_predictions[cohort+':'+scope]={'rows':panel,'scores':predictions}
        reports[cohort]={'scope':'inspected secondary analysis; no fresh independent validation',
            'sequence_overlap_excluded_in_sensitivity':excluded,'reports':contexts}
        print('Scored inspected secondary '+cohort,flush=True)
    write_new(OUT/'secondary_evaluation.json',{'cohorts':reports,'fresh_external_validation':False,
        'clinical_validation':False,'canine_validation':False,'models_selected_using_these_outcomes':False,
        'caution':'feature-repair design was informed by the former reserve failure; these analyses cannot establish independent improvement'})
    with gzip.open(OUT/'secondary_predictions.json.gz','wt') as f:json.dump(all_predictions,f,allow_nan=False)
    print('Secondary evaluations preserved; no model promoted')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['develop','secondary']);a=p.parse_args()
    {'develop':develop,'secondary':secondary}[a.phase]()
