from __future__ import annotations

import csv
import hashlib
import io
from pathlib import Path
import zipfile

from ..independent.core import AA, canonical_hla, file_hash, validate_identity

SOURCE_HASH = "1d44a5c062a48ff1d0bd05b3ca6de21a299500750b4f2de8cd20cc5998224b18"
SOURCE_URL = "https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-025-01592-9/MediaObjects/13073_2025_1592_MOESM3_ESM.zip"
TRAIN_HASH = "adf02eb5054a8aa4b6eccd3b6e0ff1200889d41ae05655fd6e55c5c347f720d9"
TRAIN_MEMBER = "data/01_data/01_Validated_neoepitopes.txt"
TRAIN_FEATURES = "data/02_feature_data/02_Validated_neoepitopes_calculated_features.tsv"
COHORTS = {
    "Muller-HiTIDE-test": {"study":"Muller-Immunity-2023-HiTIDE", "context":"autologous CD8 screening; joint minigene/peptide immunospot source definition", "primary":True},
    "Ott": {"study":"Ott-Nature-2017", "context":"vaccine-associated T-cell response; separately interpreted", "primary":False},
    "Carreno": {"study":"Carreno-Science-2015", "context":"vaccination-associated CD8 recognition; separately interpreted", "primary":False},
    "Stronen": {"study":"Stronen-Science-2016", "context":"healthy donor T-cell recognition of patient tumor antigens; not autologous response", "primary":False},
}


def observed(value):
    if value not in {"-1","0","1"}:
        raise ValueError("unexpected source assay status")
    return None if value == "-1" else value == "1"


def checked_archive(path, expected):
    if file_hash(path) != expected:
        raise ValueError("source checksum differs from audited artifact")
    return zipfile.ZipFile(path)


def training(path):
    with checked_archive(path,TRAIN_HASH) as archive:
        raw=list(csv.DictReader(io.TextIOWrapper(archive.open(TRAIN_MEMBER)),delimiter='\t'))
        feature=list(csv.DictReader(io.TextIOWrapper(archive.open(TRAIN_FEATURES)),delimiter='\t'))
        if len(raw)!=len(feature):raise ValueError('development feature counts differ')
        rows=[]
        for line,(r,f) in enumerate(zip(raw,feature),2):
            if any(r[k]!=f[k] for k in ('Patient','Mut_peptide','HLA_allele')):
                raise ValueError('development feature identity mismatch')
            if r['response'] not in {'0','1','yes','no'} or r['validation']!='Sufficient':
                raise ValueError('unresolved development assay label')
            item={'record_id':f'improve-{line:06d}', 'species':'human','endpoint':'t_cell_recognition',
                  'patient':'IMPROVE:'+r['Patient'],'study':'IMPROVE-2024', 'cohort':r['cohort'],
                  'peptide':r['Mut_peptide'],'wild_type':r['Norm_peptide'],
                  'molecule':canonical_hla(r['HLA_allele']), 'label':r['response'] in {'1','yes'},
                  'rank_el':percentile(f['RankEL_4.1']),'rank_ba':percentile(f['RankBA_4.1'])}
            validate_identity(item)
            rows.append(item)
    return rows


def percentile(value):
    import math
    value=float(value)
    if not math.isfinite(value) or not 0<=value<=100:raise ValueError('invalid source percentile')
    return value


def target_features(path):
    """Exclude labels and all source prediction/ranking/cumulative columns."""
    result=[]
    with checked_archive(path,SOURCE_HASH) as archive:
        for name in sorted(archive.namelist()):
            prefix=name.split('_')[0]
            if prefix not in COHORTS:
                continue
            if archive.getinfo(name).file_size>2_000_000:
                raise ValueError('unexpected large patient table')
            expected_patient=name.split('_features_from_pmhcs')[0]
            reader=csv.DictReader(io.TextIOWrapper(archive.open(name)),delimiter='\t')
            for line,r in enumerate(reader,2):
                if r['PatientID']!=expected_patient or r['Dataset']!=prefix:
                    raise ValueError('source patient/study identity mismatch')
                if r['MT_pep_x']!=r['MT_pep_y']:
                    raise ValueError('original and expanded peptide identity differ')
                unit=(COHORTS[prefix]['study'],r['PatientID'],r['MT_pep_y'],r['HLA_type_y'])
                item={'record_id':hashlib.sha256((name+':'+str(line)).encode()).hexdigest()[:24],
                      'species':'human','endpoint':'t_cell_recognition','study':COHORTS[prefix]['study'],
                      'cohort':prefix,'patient':r['PatientID'], 'molecule':canonical_hla(r['HLA_type_y']),
                      'peptide':r['MT_pep_y'],'wild_type':r['WT_pep_y'],
                      'rank_el':percentile(r['%Rank_EL']),'rank_ba':percentile(r['%Rank_BA']),
                      'source_member':name,'source_row':line,
                      'tie_breaker':hashlib.sha256(repr(unit).encode()).hexdigest()}
                validate_identity(item)
                result.append(item)
    if not result:
        raise ValueError('no audited patient-linked cohorts')
    return result


def target_outcomes(path, rows):
    """Call only after predictions and code/model hashes have been saved."""
    needed={r['source_member'] for r in rows}
    by_source={}
    with checked_archive(path,SOURCE_HASH) as archive:
        for name in needed:
            reader=csv.DictReader(io.TextIOWrapper(archive.open(name)),delimiter='\t')
            for line,r in enumerate(reader,2):
                by_source[(name,line)]=(r['PatientID'],r['MT_pep_y'],canonical_hla(r['HLA_type_y']),observed(r['VALIDATED']))
    result=[]
    for r in rows:
        patient,peptide,molecule,label=by_source[(r['source_member'],r['source_row'])]
        if (patient,peptide,molecule)!=(r['patient'],r['peptide'],r['molecule']):
            raise ValueError('outcome join identity mismatch')
        result.append({**r,'label':label})
    return result


def eligibility(row, *, species='human', unit='peptide_hla'):
    reasons=[]
    if row.get('species')!=species:reasons.append('species mismatch')
    if row.get('unit', 'peptide_hla')!=unit:reasons.append('pooled/whole-antigen outcome is not an individual peptide outcome')
    if row.get('endpoint')!='t_cell_recognition':reasons.append('endpoint mismatch')
    if not row.get('patient'):reasons.append('patient identity missing')
    if not row.get('molecule'):reasons.append('HLA/DLA restriction missing')
    if not row.get('peptide'):reasons.append('peptide sequence missing')
    if row.get('label_ambiguous'):reasons.append('source outcomes conflict')
    return {'eligible':not reasons,'reasons':reasons}
