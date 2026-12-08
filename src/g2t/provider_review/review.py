from __future__ import annotations

from collections import Counter,defaultdict
import csv
from datetime import datetime,timezone
import gzip
import hashlib
import io
import json
from pathlib import Path,PurePosixPath
import re
import zipfile

from ..independent.core import AA,canonical_hla,digest,file_hash,metrics,write_new
from ..cohort_validation import models
from ..research.overlap import SequenceIndex

ARCHIVE_SHA='0ecdcdf7bce3818b849cec0c26d12601f88d4b32d7acd6091c4d1d9747f0ebe5'
ENV_SHA='3d9e7827b3b449e16ce67ba1eeb8ddbf3b0009a0da59cbaa2d87a2adbd0f0609'
PRIMARY='Muller-HiTIDE-test'
MODEL_ROOT=Path('outputs/patient_linked_validation_20261123/human_model_02')
PLAN={
 'purpose':'coverage extension and retrospective reassessment of the already-frozen human baseline; not a new untouched patient cohort',
 'primary_cohort':PRIMARY,'fitting':'none; reuse human_model_02 selected numeric model and its existing calibration',
 'assay_label_provenance':'Provider confirms all actual response labels are experimental immuno-assay results, not computationally assigned. -1 is an unknown/untested sentinel, not a response label.',
 'hla_provenance':'Restriction chosen computationally; the corresponding peptide-HLA combination is evaluated by the immuno-assay. The joint assay endpoint can fail through binding or recognition without isolating the failed component.',
 'claim_scope':'joint peptide-HLA assay-result prediction on the supplied panel. Assay-specific evidence is not, by itself, validation of every upstream variant call, natural tumor processing/presentation, vaccine safety or clinical benefit.',
 'response_mapping':{'0':'experimental negative','1':'experimental positive','-1':'unknown/untested'},
 'eligibility':'frozen model supports canonical 8-12 aa human HLA-A/B/C peptide rows; all other rows retained as unscored',
 'overlap':'flag exact/one-edit/I-L matches to fitting and calibration sequences. Report all supported assayed rows and a sequence-disjoint sensitivity subset. No refit or outcome-driven exclusions.',
 'metrics':'AUROC, tie-aware AP and Brier on known assayed rows; raw and frozen calibrated scores. Unknowns never become negatives.',
 'top_k':'top10 source rows per patient by raw score and peptide/HLA-derived hash; unknown-label precision bounds, duplicate units audited',
 'comparators':'provided EL/BA percentile ranking only; no probability interpretation or Brier for percentile ranks',
 'uncertainty':'500 patient-cluster bootstrap draws, seed9023, percentile 95% absolute AUROC/AP intervals',
 'prior_exposure':'11 HiTIDE patients and truncated labels already inspected. This corrects panel coverage and never resets prior exposure.',
 'other_cohorts':'catalogue NCI-train/NCI-test/TESLA, including header-only files; do not relabel already-used cohorts as new independent validation',
 'environment':'record software versions/builds from YAML as data; do not install it, execute bundled material, or infer model-weight hashes from package versions',
 'canine':'no canine extrapolation; supplied archive is human only',
 'promotion':'none; no automatic clinical use or replacement of previous frozen models'}


def now():return datetime.now(timezone.utc).isoformat()


def fingerprint():
    from ..independent import core
    from ..research import overlap
    return digest({'provider_review':{p.name:file_hash(p) for p in sorted(Path(__file__).parent.glob('*.py'))},
                   'frozen_model_execution':file_hash(models.__file__),'core':file_hash(core.__file__),
                   'overlap':file_hash(overlap.__file__)})


def response(value):
    if value not in {'0','1','-1'}:raise ValueError('unreviewed assay status; unknown is not negative')
    return None if value=='-1' else value=='1'


def environment(path):
    if file_hash(path)!=ENV_SHA:raise ValueError('environment export changed')
    packages={}
    for line in Path(path).read_text().splitlines():
        match=re.fullmatch(r'\s*-\s+([A-Za-z0-9_.-]+)(==|=)([^\s#]+)\s*',line)
        if match:packages[match[1]]=match[3]
    key_names=['python','numpy','pandas','scikit-learn','mhcflurry','mhcgnomes','tensorflow','keras','xgboost','py-xgboost','ensembl-vep']
    return {'sha256':ENV_SHA,'package_pins':packages,'selected_pins':{k:packages[k] for k in key_names if k in packages},
            'platform':'Linux/CUDA build identifiers present; export not installed into this workspace',
            'model_artifact_distinction':'Software dependency versions/builds are recorded. No trained weight files/checksums are supplied by the environment export itself.',
            'uploaded_material_executed':False}


def inventory(path):
    if file_hash(path)!=ARCHIVE_SHA:raise ValueError('received archive checksum changed')
    result=[]
    with zipfile.ZipFile(path) as archive:
        for info in archive.infolist():
            pure=PurePosixPath(info.filename)
            if pure.is_absolute() or '..' in pure.parts:raise ValueError('unsafe archive path')
            if (info.external_attr>>16)&0o170000==0o120000:raise ValueError('archive symlink unsupported')
            if info.is_dir():continue
            if info.flag_bits&1:raise ValueError('encrypted member unsupported')
            if not pure.name.endswith('.tsv.validation') or info.file_size>150_000_000:raise ValueError('unexpected source member')
            cohort=pure.name.split('_')[0]
            if cohort not in {PRIMARY,'Muller-NCI-train','Muller-NCI-test','Muller-TESLA-test'}:raise ValueError('unexpected cohort')
            result.append({'member':info.filename,'name':pure.name,'cohort':cohort,'bytes':info.file_size,'zip_crc32':f'{info.CRC:08x}'})
    if len({s['member'] for s in result})!=len(result) or len({s['name'] for s in result})!=len(result):
        raise ValueError('duplicate archive member identity')
    return result


def source_rows(archive,members):
    csv.field_size_limit(8_000_000)
    with zipfile.ZipFile(archive) as z:
        for spec in sorted(members,key=lambda r:r['member']):
            expected=spec['name'].split('_features_from_pmhcs')[0]
            with z.open(spec['member']) as binary:
                reader=csv.DictReader(io.TextIOWrapper(binary,encoding='utf-8-sig'),delimiter='\t')
                required={'Dataset','PatientID','MT_pep_x','MT_pep_y','WT_pep_y','HLA_type_y','VALIDATED','%Rank_EL','%Rank_BA'}
                if not required<=set(reader.fieldnames or []):raise ValueError('unreviewed source schema')
                for line,raw in enumerate(reader,2):
                    if None in raw or any(v is None for v in raw.values()):raise ValueError('source row width differs from header')
                    if raw['PatientID']!=expected or raw['Dataset']!=spec['cohort']:raise ValueError('source patient/cohort differs from filename')
                    yield spec,line,raw


def feature_row(spec,line,raw):
    p=raw['MT_pep_y'];reasons=[]
    try:h=canonical_hla(raw['HLA_type_y'])
    except ValueError:h=raw['HLA_type_y'];reasons.append('unsupported HLA')
    if not 8<=len(p)<=12 or set(p)-set(AA):reasons.append('unsupported peptide alphabet/length')
    if raw['MT_pep_x']!=p:reasons.append('source versus expanded peptide mismatch')
    ranks={}
    import math
    for key,column in [('rank_el','%Rank_EL'),('rank_ba','%Rank_BA')]:
        try:
            v=float(raw[column]);ranks[key]=v if math.isfinite(v) and 0<=v<=100 else None
        except ValueError:ranks[key]=None
    unit=(raw['PatientID'],p,h)
    return {'record_id':digest([spec['name'],line])[:24],'source_member':spec['member'],'source_row':line,
            'patient':raw['PatientID'],'cohort':spec['cohort'],'species':'human','unit':'peptide_hla',
            'endpoint':'t_cell_recognition','peptide':p,'wild_type':raw['WT_pep_y'],'molecule':h,
            **ranks,'eligible':not reasons,'unscored_reasons':reasons,'tie_breaker':digest(unit),'label':None}


def load_frozen_model():
    from ..cohort_validation.experiment import fingerprint as original_fingerprint
    frozen=json.loads((MODEL_ROOT/'freeze.json').read_text())
    if frozen['code_hash']!=original_fingerprint():raise ValueError('previous frozen analytical code changed')
    for name,sha in frozen['files'].items():
        if file_hash(MODEL_ROOT/name)!=sha:raise ValueError('previous frozen artifact changed: '+name)
    exported=json.loads((MODEL_ROOT/'models.json').read_text())
    return exported['selected'],file_hash(MODEL_ROOT/'models.json'),file_hash(MODEL_ROOT/'freeze.json')


def freeze(archive,env,output):
    import numpy,scipy,sklearn
    output=Path(output)
    if output.exists() and any(output.iterdir()):raise ValueError('use a new empty output directory')
    output.mkdir(parents=True,exist_ok=True)
    members=inventory(archive);env_info=environment(env);bundle,model_hash,old_freeze_hash=load_frozen_model()
    write_new(output/'provenance.json',{'received_archive_sha256':ARCHIVE_SHA,'archive_members':members,
              'file_counts':dict(Counter(s['cohort'] for s in members)),'environment':env_info,
              'assay_label_source':'experimental immuno-assays, provider-confirmed in correspondence supplied by the user',
              'restriction_source':'computationally chosen HLA, tested within the corresponding assay',
              'trained_weight_files_in_received_archive':0,'genomic_raw_reads_in_received_archive':0,
              'redistribution_permission':'not established here; provider files are retained locally and not republished',
              'data_sent_externally':False})
    plan={**PLAN,'created_utc':now(),'code_hash':fingerprint(),'source_sha256':ARCHIVE_SHA,'environment_sha256':ENV_SHA,
          'model_file_sha256':model_hash,'original_model_freeze_sha256':old_freeze_hash,'selected_model_kind':bundle['model']['kind'],
          'runtime':{'numpy':numpy.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__}}
    write_new(output/'plan.json',plan)
    split=json.loads((MODEL_ROOT/'split_audit.json').read_text())
    from ..cohort_validation.data import training
    development={r['record_id']:r for r in training('work/independent_validation_20261123/improve_data.zip')}
    ref=[development[i] for i in split['fit_records']+split['calibration_records']]
    index=SequenceIndex(ref)
    primary=[m for m in members if m['cohort']==PRIMARY];counts=Counter();lengths=Counter();top=defaultdict(list);batch=[]
    overlap_counts=Counter();overlap_patients=set()
    def flush(stream):
        if not batch:return
        eligible=[r for r in batch if r['eligible']]
        raw_scores=models.predict(bundle['model'],eligible) if eligible else []
        calibrated_scores=models.calibrated(bundle['model'],bundle['calibration'],eligible) if eligible else []
        scores=iter(zip(raw_scores,calibrated_scores))
        for row in batch:
            p,pc=next(scores) if row['eligible'] else (None,None)
            row['score']=p;row['calibrated_score']=pc
            stream.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
            if p is not None:
                q=top[row['patient']];q.append({k:row[k] for k in ['record_id','score','tie_breaker','patient']})
                q.sort(key=lambda r:(-r['score'],r['tie_breaker']));del q[10:]
        batch.clear()
    with (output/'predictions.jsonl.gz').open('xb') as binary:
        with gzip.GzipFile(fileobj=binary,mode='wb',mtime=0) as compressed:
            with io.TextIOWrapper(compressed,encoding='utf-8') as stream:
                for spec,line,raw in source_rows(archive,primary):
                    row=feature_row(spec,line,raw);row['development_sequence_matches']=[k for k,ids in index.matches(row['peptide']).items() if ids]
                    if row['development_sequence_matches']:
                        overlap_patients.add(row['patient']);overlap_counts.update(row['development_sequence_matches'])
                    counts['rows']+=1;counts['eligible']+=row['eligible'];counts[row['patient']]+=1;lengths[len(row['peptide'])]+=1
                    batch.append(row)
                    if len(batch)>=4096:flush(stream)
                flush(stream)
    summary={'counts':dict(counts),'peptide_lengths':dict(lengths),'top10_source_rows':dict(top),
             'development_overlap_rows_by_type':dict(overlap_counts),'patients_with_development_matches':sorted(overlap_patients)}
    write_new(output/'feature_audit.json',summary)
    names=['plan.json','provenance.json','feature_audit.json','predictions.jsonl.gz']
    write_new(output/'freeze.json',{'created_utc':now(),'code_hash':fingerprint(),'source_sha256':ARCHIVE_SHA,
              'model_file_sha256':model_hash,'files':{n:file_hash(output/n) for n in names}})
    return {'primary_rows':counts['rows'],'scored_rows':counts['eligible'],'lengths':dict(lengths),'model_refitted':False}


def absolute_ci(rows):
    import numpy as np
    from sklearn.metrics import roc_auc_score,average_precision_score
    groups=defaultdict(list)
    for i,row in enumerate(rows):groups[row['patient']].append(i)
    buckets=list(groups.values());rng=np.random.default_rng(9023);values={'auroc':[],'average_precision':[]}
    y=np.asarray([r['label'] for r in rows],dtype=int);p=np.asarray([r['score'] for r in rows])
    for _ in range(500):
        idx=[i for j in rng.integers(0,len(buckets),len(buckets)) for i in buckets[j]]
        if len(set(y[idx]))<2:continue
        values['auroc'].append(float(roc_auc_score(y[idx],p[idx])))
        values['average_precision'].append(float(average_precision_score(y[idx],p[idx])))
    return {'unit':'patient','patients':len(groups),'replicates':500,'seed':9023,
            'percentile_95':{k:np.quantile(v,[.025,.975]).tolist() if v else None for k,v in values.items()},
            'usable_replicates':{k:len(v) for k,v in values.items()}}


def evaluate(archive,output):
    output=Path(output);frozen=json.loads((output/'freeze.json').read_text())
    if frozen['code_hash']!=fingerprint() or file_hash(archive)!=frozen['source_sha256']:raise ValueError('source/code changed since freeze')
    for name,sha in frozen['files'].items():
        if file_hash(output/name)!=sha:raise ValueError('frozen file changed: '+name)
    bundle,current_model_hash,_=load_frozen_model()
    if current_model_hash!=frozen['model_file_sha256']:raise ValueError('model changed')
    provenance=json.loads((output/'provenance.json').read_text());members=provenance['archive_members']
    primary=[s for s in members if s['cohort']==PRIMARY]
    summary=json.loads((output/'feature_audit.json').read_text());topids={r['record_id'] for q in summary['top10_source_rows'].values() for r in q}
    write_new(output/'outcome_access.json',{'created_utc':now(),'freeze_sha256':file_hash(output/'freeze.json'),
        'statement':'Begin local decoding of the expanded matrices. Prior truncated HiTIDE outcomes were already inspected; no new-cohort blindness claim.'})
    known=[];unknown=0;unscored=Counter();toplabels={};units=set();duplicates=0
    old=json.loads((MODEL_ROOT/'joined_outcomes.json').read_text())['rows']
    oldmap=defaultdict(list)
    for r in old:
        if r['cohort']==PRIMARY:oldmap[(r['patient'],r['peptide'],r['molecule'])].append(r)
    oldprediction=json.loads((MODEL_ROOT/'predictions.json').read_text())
    oldscores={r['record_id']:p for r,p in zip(oldprediction['rows'],oldprediction['scores']['selected']['raw'])}
    old_consistency={'matched_full_rows':0,'label_disagreements':0,'max_frozen_score_difference':0.,'prior_unique_units':len(oldmap)}
    seen_old=set()
    with gzip.open(output/'predictions.jsonl.gz','rt') as stream:
        predictions=(json.loads(line) for line in stream)
        for spec,line,raw in source_rows(archive,primary):
            row=next(predictions,None)
            try:expected_molecule=canonical_hla(raw['HLA_type_y'])
            except ValueError:expected_molecule=raw['HLA_type_y']
            if row is None or (row['source_member'],row['source_row'],row['patient'],row['peptide'],row['molecule'])!=(spec['member'],line,raw['PatientID'],raw['MT_pep_y'],expected_molecule):
                raise ValueError('outcome/prediction identity mismatch')
            y=response(raw['VALIDATED']);row['label']=y
            key=(row['patient'],row['peptide'],row['molecule'])
            if key in units:duplicates+=1
            units.add(key)
            if row['record_id'] in topids:toplabels[row['record_id']]=y
            if key in oldmap:
                seen_old.add(key);old_consistency['matched_full_rows']+=1
                old_consistency['label_disagreements']+=any(y!=r['label'] for r in oldmap[key])
                if row['score'] is not None:
                    old_consistency['max_frozen_score_difference']=max(old_consistency['max_frozen_score_difference'],
                        max(abs(row['score']-oldscores[r['record_id']]) for r in oldmap[key]))
            if y is None:unknown+=1
            elif row['score'] is None:unscored['experimental_positive' if y else 'experimental_negative']+=1
            else:known.append(row)
        if next(predictions,None) is not None:raise ValueError('extra frozen predictions')
    old_consistency['prior_units_missing_from_full']=len(set(oldmap)-seen_old)
    primary_metrics=metrics(known);calibrated=metrics([{**r,'score':r['calibrated_score']} for r in known])
    disjoint=[r for r in known if not r['development_sequence_matches']]
    by_unit=defaultdict(list)
    for r in known:by_unit[(r['patient'],r['peptide'],r['molecule'])].append(r)
    conflicts=[key for key,values in by_unit.items() if len({r['label'] for r in values})>1]
    unique=[v[0] for key,v in by_unit.items() if key not in conflicts]
    comparators={}
    from sklearn.metrics import roc_auc_score,average_precision_score
    for key in ['rank_el','rank_ba']:
        valid=[r for r in known if r[key] is not None]
        comparators[key]={'rows':len(valid),'auroc':float(roc_auc_score([r['label'] for r in valid],[-r[key] for r in valid])),
                          'average_precision':float(average_precision_score([r['label'] for r in valid],[-r[key] for r in valid])),
                          'scope':'provided upstream ranking comparator; no Brier/probability or complete training-lineage claim'}
    cases=[]
    for patient,q in sorted(summary['top10_source_rows'].items()):
        hits=sum(toplabels[r['record_id']] is True for r in q);missing=sum(toplabels[r['record_id']] is None for r in q)
        cases.append({'patient':patient,'selected_rows':len(q),'known_hits':hits,'unknown_selected':missing,
                      'precision_lower':hits/len(q),'precision_upper':(hits+missing)/len(q)})
    result={'created_utc':now(),'status':'full supplied HiTIDE panel reassessment of an unchanged frozen human model',
       'all_source_rows':summary['counts']['rows'],'unknown_outcome_rows':unknown,'unscored_known_outcomes':dict(unscored),
       'raw_score_metrics':primary_metrics,'frozen_calibrated_metrics':calibrated,
       'source_duplicate_peptide_hla_rows':duplicates,'conflicting_known_assay_units':len(conflicts),
       'unique_consistent_assay_unit_metrics':metrics(unique) if unique else None,
       'sequence_disjoint_sensitivity_metrics':metrics(disjoint) if disjoint else None,
       'patient_bootstrap':absolute_ci(known),'ranking_comparators':comparators,
       'top10_source_rows_per_patient':cases,'old_truncated_panel_consistency':old_consistency,
       'provider_experimental_label_confirmation_incorporated':True,'model_refitted_or_selected_again':False,
       'new_independent_patient_cohort':False,'canine_validation':False,'clinical_validation':False,
       'limitations':['Panel extension of already inspected patients, not a new patient cohort.',
          'Source assays evaluate the tested prediction endpoint; assay-specific natural-processing, raw-variant and clinical-efficacy claims require separate evidence.',
          'Unknown source statuses remain unknown; top-K accuracy on untested candidates is bounded rather than fabricated.',
          'Dependency versions do not by themselves provide trained weight-file checksums. Supplied precomputed features are used without regenerating them.']}
    write_new(output/'assayed_predictions.json',{'rows':known})
    write_new(output/'evaluation.json',result)
    return {k:result[k] for k in ['all_source_rows','unknown_outcome_rows','raw_score_metrics','old_truncated_panel_consistency']}


def catalog(archive,output):
    members=inventory(archive);stats={s['name']:{'cohort':s['cohort'],'rows':0,'statuses':Counter(),'patient_id_from_filename':s['name'].split('_features_from_pmhcs')[0]} for s in members}
    for spec,line,raw in source_rows(archive,members):
        response(raw['VALIDATED'])
        s=stats[spec['name']];s['rows']+=1;s['statuses'].update([raw['VALIDATED']])
    cohorts=defaultdict(lambda:{'files':0,'files_with_data':0,'rows':0,'statuses':Counter()})
    for s in stats.values():
        c=cohorts[s['cohort']];c['files']+=1;c['files_with_data']+=s['rows']>0;c['rows']+=s['rows'];c['statuses'].update(s['statuses'])
    result={'source_sha256':ARCHIVE_SHA,'cohorts':dict(cohorts),'files':stats,
            'experimental_labels_provider_confirmed':True,'status_mapping':PLAN['response_mapping'],
            'all_members_streamed_and_zip_crc_checked':True,'code_or_environment_executed':False,
            'interpretation':'NCI and TESLA are previously used/inspected sources, not newly independent tests. Empty files are retained in the inventory.'}
    write_new(Path(output)/'complete_archive_catalog.json',result)
    return result['cohorts']
