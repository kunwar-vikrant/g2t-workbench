from __future__ import annotations

from collections import Counter,defaultdict
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path

from ..independent.core import digest,file_hash,metrics,write_new
from ..independent.human import purge
from . import data,models

KINDS=('composition_lr','position_wt_lr','position_wt_forest','binding_position_lr')
PLAN={
 'experiment_id':'patient-linked-human-02','species':'human','endpoint':'t_cell_recognition',
 'development':'IMPROVE 70 published patients; all external cohorts excluded from fitting and model selection',
 'split':'14 development patients selected by SHA256(seed=9023, patient ID) for calibration; 56 for model selection/fitting',
 'selection':'five patient-group folds, training-only exact/one-edit/I-L purge against validation fold; choose highest macro patient AP on patients with positives, ties in fixed candidate order',
 'candidates':list(KINDS),'tuning':'four fixed candidates; no external outcome-driven tuning',
 'lr':'unweighted L2 C=0.1; training-only StandardScaler; max_iter=2500',
 'forest':'160 trees, max_depth=6, min_samples_leaf=30, max_features=0.5, bootstrap, seed9023; no class weighting',
 'sequence_features':'composition, length, HLA one-hot, WT composition/difference, first/last 3 residues, mutation anchors, chemical-group fractions; explicit missing-WT flag',
 'binding_features':'candidate binding_position_lr additionally uses log1p and squared log1p NetMHCpan4.1 EL/BA percentiles from original tables',
 'excluded_columns':['PredictedProbability','Rank','VALID_N_TESTED','VALID_CUMSUM','PROBA_CUMSUM','ln_NumTested','PRIME_rank','PRIME_score','ML_pipeline'],
 'binding_provenance':'Both author feature definitions identify NetMHCpan4.1. Exact upstream weights/training/teacher/selection lineage not supplied; no fully independent end-to-end pipeline claim.',
 'deduplication':'collapse consistent development patient/peptide/HLA duplicates; fail on conflicting labels; external source records retained with duplicate audit',
 'sequence_purge':'remove development rows matching ANY external peptide exactly, one substitution/indel or I-L equivalence; purge final fit also against calibration sequences',
 'primary_test':'all available HiTIDE patient exports, 11 patients; screened-only outcome metrics plus unknown-outcome top10 bounds on complete AVAILABLE exports',
 'other_tests':'Ott, Carreno and Stronen separately: vaccination, autologous and healthy-donor contexts cannot be pooled into one claim',
 'coverage_limit':'source files are author-ranked top1000 exports, not full original candidate panels; conditional exploratory validation only',
 'calibration':'Platt scaling on separate development patients only; report raw ranking and calibrated metrics separately; no external recalibration',
 'uncertainty':'300 paired patient-cluster bootstrap draws, seed9023; primary global AUROC/AP differences, not clinical effect',
 'ranking':'per patient top10 using label-independent sequence/HLA hash to break ties, never the source author rank',
 'promotion':'never automatic; old genome/window/peptide models unchanged; no canine transfer or clinical validation',
 'public_data_statement':'public sources contain labels; paper aggregate results known during qualification; only local outcome decoding occurs after freeze, not a prospective blindness attestation'}


def now():return datetime.now(timezone.utc).isoformat()


def fingerprint():
    from ..independent import core,human
    from ..research import overlap
    paths=list(Path(__file__).parent.glob('*.py'))+[Path(m.__file__) for m in (core,human,overlap)]
    return digest({str(p.relative_to(Path(__file__).parents[1])):file_hash(p) for p in sorted(paths)})


def unique_training(rows):
    seen={};kept=[];duplicates=[]
    for r in rows:
        key=(r['patient'],r['peptide'],r['molecule'])
        if key in seen:
            if (seen[key]['label'],seen[key]['wild_type'],seen[key]['rank_el'],seen[key]['rank_ba'])!=(r['label'],r['wild_type'],r['rank_el'],r['rank_ba']):
                raise ValueError('conflicting development duplicate')
            duplicates.append(r['record_id'])
        else:seen[key]=r;kept.append(r)
    return kept,duplicates


def patient_ap(rows,scores):
    from sklearn.metrics import average_precision_score
    grouped=defaultdict(list)
    for r,p in zip(rows,scores):grouped[r['patient']].append((r['label'],p))
    values=[]
    for patient,pairs in grouped.items():
        if any(y for y,p in pairs):values.append(float(average_precision_score([y for y,p in pairs],[p for y,p in pairs])))
    return sum(values)/len(values) if values else None


def freeze(train_archive,target_archive,output):
    import numpy as np
    import sklearn,scipy
    from sklearn.model_selection import GroupKFold
    output=Path(output)
    if output.exists() and any(output.iterdir()):raise ValueError('use a new empty run directory')
    output.mkdir(parents=True,exist_ok=True)
    target=data.target_features(target_archive)
    training,duplicates=unique_training(data.training(train_archive))
    training,external_purge=purge(training,target)
    patients=sorted({r['patient'] for r in training},key=lambda p:hashlib.sha256(('9023:'+p).encode()).hexdigest())
    calibration_patients=set(patients[:14]);fit_patients=set(patients[14:])
    calibration=[r for r in training if r['patient'] in calibration_patients]
    fitting=[r for r in training if r['patient'] in fit_patients]
    fitting,calibration_purge=purge(fitting,calibration)
    if len(fit_patients)<10 or not calibration:raise ValueError('insufficient development patient groups')
    plan={**PLAN,'created_utc':now(),'code_hash':fingerprint(),'train_sha256':data.TRAIN_HASH,'target_sha256':data.SOURCE_HASH,
          'fit_patients':sorted(fit_patients),'calibration_patients':sorted(calibration_patients),
          'runtime':{'numpy':np.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__},
          'source_url':data.SOURCE_URL}
    write_new(output/'plan.json',plan)
    write_new(output/'split_audit.json',{'external_purge':external_purge,'calibration_purge':calibration_purge,
             'duplicate_rows_collapsed':duplicates,'fit_records':[r['record_id'] for r in fitting],
             'calibration_records':[r['record_id'] for r in calibration],
             'fit_positives':sum(r['label'] for r in fitting),'calibration_positives':sum(r['label'] for r in calibration)})
    groups=[r['patient'] for r in fitting];cv=GroupKFold(n_splits=5)
    candidate_scores={k:[None]*len(fitting) for k in KINDS};fold_audit=[]
    for fold,(train_idx,valid_idx) in enumerate(cv.split(np.zeros(len(fitting)),groups=groups)):
        fit_rows=[fitting[i] for i in train_idx];valid=[fitting[i] for i in valid_idx]
        fit_rows,audit=purge(fit_rows,valid)
        fold_audit.append({'fold':fold,'training_patients':sorted({r['patient'] for r in fit_rows}),
                           'validation_patients':sorted({r['patient'] for r in valid}),
                           'training_rows_after_purge':len(fit_rows),'purged':audit['excluded_rows']})
        for kind in KINDS:
            fitted=models.fit(fit_rows,kind);scores=models.predict(fitted,valid)
            for i,p in zip(valid_idx,scores):candidate_scores[kind][int(i)]=p
        print(f'Completed development patient fold {fold+1}/5',flush=True)
    selection={k:{'macro_patient_ap':patient_ap(fitting,v),
                  'pooled':metrics([{**r,'score':p} for r,p in zip(fitting,v)])}
               for k,v in candidate_scores.items()}
    if any(v['macro_patient_ap'] is None for v in selection.values()):raise ValueError('missing selection metric')
    selected=max(KINDS,key=lambda k:selection[k]['macro_patient_ap'])
    write_new(output/'development_cv.json',{'selected':selected,'candidates':selection,'fold_audit':fold_audit,
               'warning':'CV selected among four candidates; selected CV performance is optimistic and is not external confirmation.'})
    exported={};predictions={}
    for name,kind in (('baseline','composition_lr'),('selected',selected)):
        model=models.fit(fitting,kind);cal=models.calibrate(model,calibration)
        exported[name]={'model':model,'calibration':cal,'species':'human','unit':'peptide_hla','endpoint':'t_cell_recognition'}
        predictions[name]={'raw':models.predict(model,target),'calibrated':models.calibrated(model,cal,target)}
    write_new(output/'models.json',exported)
    write_new(output/'predictions.json',{'created_utc':now(),'rows':target,'scores':predictions,'model_digest':digest(exported)})
    names=('plan.json','split_audit.json','development_cv.json','models.json','predictions.json')
    write_new(output/'freeze.json',{'created_utc':now(),'code_hash':fingerprint(),
              'target_sha256':data.SOURCE_HASH,'files':{n:file_hash(output/n) for n in names}})
    return {'selected':selected,'cv_macro_patient_ap':{k:v['macro_patient_ap'] for k,v in selection.items()},
            'fit_rows':len(fitting),'calibration_rows':len(calibration),'external_available_rows':len(target)}


def topk_bounds(rows,scores,k=10):
    groups=defaultdict(list)
    for r,p in zip(rows,scores):groups[r['patient']].append({**r,'score':p})
    cases=[]
    for patient,items in sorted(groups.items()):
        chosen=sorted(items,key=lambda r:(-r['score'],r['tie_breaker']))[:k]
        positives=sum(r['label'] is True for r in chosen);unknown=sum(r['label'] is None for r in chosen)
        total_positives=sum(r['label'] is True for r in items)
        cases.append({'patient':patient,'available_rows':len(items),'selected':len(chosen),
                      'known_hits':positives,'unknown_selected':unknown,'known_positives_in_available_export':total_positives,
                      'precision_lower':positives/len(chosen),'precision_upper':(positives+unknown)/len(chosen),
                      'recall_of_known_positives':positives/total_positives if total_positives else None})
    return {'k':k,'unit':'per-patient AVAILABLE exported rows; original full candidate universe is truncated',
            'cases':cases,'selected':sum(c['selected'] for c in cases),'known_hits':sum(c['known_hits'] for c in cases),
            'unknown_selected':sum(c['unknown_selected'] for c in cases)}


def bootstrap(rows,selected,baseline):
    import numpy as np
    from sklearn.metrics import roc_auc_score,average_precision_score
    groups=defaultdict(list)
    for i,r in enumerate(rows):groups[r['patient']].append(i)
    buckets=list(groups.values());rng=np.random.default_rng(9023);values={'auroc':[],'average_precision':[]}
    y=np.asarray([r['label'] for r in rows],dtype=int);a=np.asarray(selected);b=np.asarray(baseline)
    for _ in range(300):
        idx=[i for j in rng.integers(0,len(buckets),len(buckets)) for i in buckets[j]]
        if len(set(y[idx]))<2:continue
        for name,fn in [('auroc',roc_auc_score),('average_precision',average_precision_score)]:
            values[name].append(float(fn(y[idx],a[idx])-fn(y[idx],b[idx])))
    return {'unit':'patient','patients':len(groups),'replicates':300,'seed':9023,
            'selected_minus_refitted_baseline_95':{k:{'interval':np.quantile(v,[.025,.975]).tolist() if v else None,
                     'usable_replicates':len(v)} for k,v in values.items()},
            'scope':'conditional on available source exports and assay definitions; no clinical-benefit inference'}


def evaluate(target_archive,output):
    output=Path(output);frozen=json.loads((output/'freeze.json').read_text())
    if frozen['code_hash']!=fingerprint() or file_hash(target_archive)!=frozen['target_sha256']:
        raise ValueError('code/source changed since prediction freeze')
    for name,expected in frozen['files'].items():
        if file_hash(output/name)!=expected:raise ValueError('frozen artifact changed: '+name)
    saved=json.loads((output/'predictions.json').read_text());exported=json.loads((output/'models.json').read_text())
    if digest(exported)!=saved['model_digest']:raise ValueError('model digest mismatch')
    max_error=0.
    for name,bundle in exported.items():
        for key,actual in [('raw',models.predict(bundle['model'],saved['rows'])),
                           ('calibrated',models.calibrated(bundle['model'],bundle['calibration'],saved['rows']))]:
            error=max(abs(a-b) for a,b in zip(actual,saved['scores'][name][key]));max_error=max(error,max_error)
    if max_error>1e-12:raise ValueError('numeric predictions fail replay')
    write_new(output/'outcome_access.json',{'created_utc':now(),'freeze_sha256':file_hash(output/'freeze.json'),
              'statement':'local outcome decoding begins; public row outcomes now inspected; no repeat pristine-test claim'})
    rows=data.target_outcomes(target_archive,saved['rows']);reports={}
    for cohort,definition in data.COHORTS.items():
        idx=[i for i,r in enumerate(rows) if r['cohort']==cohort];subset=[rows[i] for i in idx]
        known=[i for i in idx if rows[i]['label'] is not None]
        comparison={}
        for name in exported:
            comparison[name]={key:metrics([{**rows[i],'score':saved['scores'][name][key][i]} for i in idx]) for key in ('raw','calibrated')}
            comparison[name]['macro_patient_ap_assayed']=patient_ap([rows[i] for i in known],[saved['scores'][name]['raw'][i] for i in known])
            comparison[name]['top10_available_export']=topk_bounds(subset,[saved['scores'][name]['raw'][i] for i in idx])
        reports[cohort]={'definition':definition,'available_rows':len(idx),'assayed_rows':len(known),
            'unknown_rows':len(idx)-len(known),'patients':len({r['patient'] for r in subset}),
            'duplicate_patient_peptide_hla_rows':len(subset)-len({(r['patient'],r['peptide'],r['molecule']) for r in subset}),
            'models':comparison,'patient_bootstrap':bootstrap([rows[i] for i in known],
                [saved['scores']['selected']['raw'][i] for i in known],[saved['scores']['baseline']['raw'][i] for i in known])}
    result={'created_utc':now(),'reports':reports,'max_replay_error':max_error,'freeze_sha256':file_hash(output/'freeze.json'),
            'status':'patient-linked conditional external-source test; top1000 source truncation prevents full-panel validation',
            'clinical_validation':False,'canine_validation':False,'old_models_changed':False,
            'limitations':['Published pseudonymous patient IDs support clustering; no universal cross-study identity resolution.',
                'Source export is conditional on another model’s top1000 selection; excluded candidates cannot be recovered here.',
                'No source prediction, rank, cumulative-label or test-outcome-derived features used. Binding features use provided upstream ranks with incomplete training lineage.',
                'Calibration uses development patients; external calibrated scores are not personal treatment-response probabilities.',
                'Vaccination, autologous CD8 screening and healthy-donor contexts are reported separately.',
                'No automatic deployment or clinical promotion; newly inspected cohorts cannot be reused for future confirmation.']}
    write_new(output/'joined_outcomes.json',{'rows':rows})
    write_new(output/'evaluation.json',result)
    return {k:{'patients':r['patients'],'assayed':r['assayed_rows'],
               'selected_auroc':r['models']['selected']['raw']['auroc'],
               'baseline_auroc':r['models']['baseline']['raw']['auroc'],
               'selected_ap':r['models']['selected']['raw']['average_precision'],
               'baseline_ap':r['models']['baseline']['raw']['average_precision']} for k,r in reports.items()}
