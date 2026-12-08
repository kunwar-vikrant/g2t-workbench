"""Read only candidate features; preserve published assay outcomes for later use.

The Ketelaars workbook declares A1 although its sheet contains 8,104 rows.
Read actual XML rows, not the workbook's incorrect cached used-range dimension.
No archive member is extracted or executed.
"""
from __future__ import annotations
from collections import Counter,defaultdict
import csv
import io
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

from g2t.independent.core import AA,canonical_hla,digest,file_hash,write_new
from g2t.research.overlap import SequenceIndex

NS='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
RAW=Path('work/research_outreach_20261123')
OUT=Path('outputs/research_outreach_20261123')


def read_sheet(path):
    with zipfile.ZipFile(path) as archive:
        strings=[]
        if 'xl/sharedStrings.xml' in archive.namelist():
            if archive.getinfo('xl/sharedStrings.xml').file_size>20_000_000:raise ValueError('oversized shared strings')
            strings=[''.join(el.text or '' for el in si.iter(NS+'t')) for si in ET.fromstring(archive.read('xl/sharedStrings.xml'))]
        if archive.getinfo('xl/worksheets/sheet1.xml').file_size>25_000_000:raise ValueError('oversized assay worksheet')
        root=ET.fromstring(archive.read('xl/worksheets/sheet1.xml'))
    result=[]
    for row in root.findall(NS+'sheetData/'+NS+'row'):
        cells={}
        for cell in row.findall(NS+'c'):
            address=cell.get('r','');match=re.fullmatch(r'([A-Z]+)([0-9]+)',address)
            if not match:raise ValueError('invalid spreadsheet cell address')
            v=cell.find(NS+'v')
            value=v.text if v is not None else ''.join(x.text or '' for x in cell.iter(NS+'t'))
            if cell.get('t')=='s':value=strings[int(value)]
            cells[match[1]]=value
        result.append((int(row.get('r')),cells))
    dimension=root.find(NS+'dimension')
    return result,{'declared_dimension':dimension.get('ref') if dimension is not None else None,
                   'actual_xml_rows':len(result),
                   'merged_ranges':[e.get('ref') for e in root.findall(NS+'mergeCells/'+NS+'mergeCell')]}


def ketelaars_features(path):
    rows,metadata=read_sheet(path)
    header=rows[0][1]
    if (header.get('A'),header.get('I'),header.get('J'),header.get('K'),header.get('L'))!=('Patient ID','WT epitope','MUT epitope','HLA','Response'):
        raise ValueError('unreviewed assay table schema')
    records=[]
    for line,cells in rows[1:]:
        if not cells.get('A') or not cells.get('J'):raise ValueError('unresolved source data row')
        peptide=cells['J'];molecule=canonical_hla(cells['K'])
        flags=[]
        if not 8<=len(peptide)<=12 or set(peptide)-set(AA):flags.append('unsupported peptide')
        wt=cells.get('I') or None
        item={'record_id':f'ketelaars2025-row-{line:05d}','source_row':line,'species':'human','unit':'peptide_hla',
              'patient_id':cells['A'],'patient_alias':cells.get('B') or None,
              'patient_namespace':'Ketelaars-iotech-2025','assay_context':cells.get('V'),
              'tumor_type':cells.get('W'),'peptide':peptide,'wild_type':wt,'hla_allele':molecule,
              'chromosome':cells.get('C'),'position':cells.get('D'),'reference_allele':cells.get('E'),
              'alternate_allele':cells.get('F'),'gene':cells.get('G'),'genome_assembly':cells.get('Y'),
              'binding_rank_raw':cells.get('N'),'expression_tpm_raw':cells.get('O'),'presentation_rank_raw':cells.get('Q'),
              'label':None,'qc_flags':flags}
        # Response, response magnitude, source RF score and other outcomes are
        # intentionally absent; raw source contains them for a later locked join.
        records.append(item)
    return records,metadata


def tg4050_features(path):
    rows,metadata=read_sheet(path);by_row=dict(rows)
    if tuple(by_row[3].get(c) for c in ['A','B','C'])!=('Patient ID','Neoantigen','Neoantigen sequence'):
        raise ValueError('unreviewed long-antigen source schema')
    patient_merges={}
    for span in metadata['merged_ranges']:
        m=re.fullmatch(r'A([0-9]+):A([0-9]+)',span)
        if m:
            start,end=map(int,m.groups());patient=by_row[start].get('A')
            if patient:
                for i in range(start,end+1):patient_merges[i]=patient
    records=[]
    for line,cells in rows:
        if line<=3:continue
        seq=(cells.get('C') or '').strip()
        if not seq or set(seq)-set(AA):continue  # exclude empty/narrative footer rows, never outcome-based filtering
        patient=cells.get('A') or patient_merges.get(line)
        records.append({'record_id':f'tg4050-row-{line:04d}','source_row':line,'patient_id':patient,
            'species':'human','unit':'long_neoantigen_stimulus_pool','neoantigen_id':cells.get('B'),
            'peptide':seq,'hla_allele':None,'label':None,
            'eligible_for_current_short_peptide_model':False,
            'reason':'bulk PBMC response to overlapping long-antigen pools, mixed CD4/CD8 and post-vaccine induction endpoint; no per-row minimal peptide/HLA restriction'})
    return records,metadata


def overlap(records,reference):
    index=SequenceIndex(reference);unique={r['peptide'] for r in records};matched={}
    for peptide in unique:
        flags=[name for name,ids in index.matches(peptide).items() if ids]
        if flags:matched[peptide]=flags
    counts=Counter();patients=set()
    for r in records:
        flags=matched.get(r['peptide'],[])
        if flags:patients.add(r['patient_id']);counts.update(flags)
    return {'matching_rows_by_type':dict(counts),'patients_with_any_match':sorted(patients),
            'interpretation':'sequence warning only; patient/study aliases and source reuse still require review'}


def main():
    records,meta=ketelaars_features(RAW/'ketelaars_supplementary_tables.xlsx')
    target,tg_meta=tg4050_features(RAW/'tg4050_dataset1.xlsx')
    references={}
    with zipfile.ZipFile('work/independent_validation_20261123/improve_data.zip') as z:
        references['development_IMPROVE']=[{'peptide':r['Mut_peptide']} for r in csv.DictReader(io.TextIOWrapper(z.open('data/01_data/01_Validated_neoepitopes.txt')),delimiter='\t')]
    references['inspected_CEDAR']=json.loads(Path('outputs/independent_validation_20261123/human_peptide_01/joined_outcomes.json').read_text())['rows']
    references['inspected_HiTIDE_Ott_Carreno_Stronen']=json.loads(Path('outputs/patient_linked_validation_20261123/human_model_02/joined_outcomes.json').read_text())['rows']
    from g2t.research.registry import Registry
    registry=Registry(Path('work/research-registry'))
    try:
        before=registry.verify()
        tesla,_=registry.dataset('tesla-s4-inspected-v1');references['inspected_TESLA']=tesla['records']
        windows=[]
        for name in ['nci-nmer-development-v2','nci-nmer-test-v2']:
            doc,_=registry.dataset(name);windows += [r['peptide'] for r in doc['records']]
        after=registry.verify();assert before==after
    finally:registry.close()
    audits={name:overlap(records,ref) for name,ref in references.items()}
    target_sequences={r['peptide'] for r in records};lengths={len(p) for p in target_sequences};contained=set()
    for window in windows:
        for length in lengths:
            for start in range(len(window)-length+1):
                seq=window[start:start+length]
                if seq in target_sequences:contained.add(seq)
    audits['prior_NCI_window_containment']={'matching_rows':sum(r['peptide'] in contained for r in records),
        'patients_with_any_match':sorted({r['patient_id'] for r in records if r['peptide'] in contained}),
        'interpretation':'different assay unit: containment is a warning, not an equivalent peptide outcome'}
    k=RAW/'ketelaars_supplementary_tables.xlsx';t=RAW/'tg4050_dataset1.xlsx'
    report={'date':'2026-11-23','new_data_used_for_training_or_tuning':False,'existing_models_changed':False,
        'ketelaars2025':{'publication':'https://doi.org/10.1016/j.iotech.2025.101062',
            'source_url':'https://ars.els-cdn.com/content/image/1-s2.0-S259001882500022X-mmc2.xlsx',
            'source_sha256':file_hash(k),'format':meta,'candidate_rows':len(records),
            'patients':len({r['patient_id'] for r in records}),
            'patient_aliases':{r['patient_id']:r['patient_alias'] for r in records},
            'contexts':dict(Counter(r['assay_context'] for r in records)),
            'lengths':dict(Counter(len(r['peptide']) for r in records)),
            'qc_flagged_rows':sum(bool(r['qc_flags']) for r in records),
            'outcome_projection':'labels are null; source Response and magnitude were not joined into feature inventory',
            'inspection_disclosure':'During initial workbook-format inspection, source rows 2, 3 and 4 (PBMC#01) were printed with NO outcomes. Do not claim complete local blindness for that patient.',
            'known_inspected_response_source_rows':[2,3,4],
            'overlap_audits':audits,
            'qualification':'strong candidate for a patient-linked CD8 recognition benchmark after patient/study provenance and overlap adjudication; not yet a confirmed independent test',
            'context_cautions':['TIL cells are expanded ex vivo; PBMC patients were selected on clinical response and sampled six weeks into ICB.',
                                'Candidates were preselected differently by cohort; conditional assay-screen performance is not clinical treatment effectiveness.']},
        'tg4050':{'publication':'https://doi.org/10.1038/s41467-026-76667-1',
            'source_url':'https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-76667-1/MediaObjects/41467_2026_76667_MOESM3_ESM.xlsx',
            'source_sha256':file_hash(t),'format':tg_meta,'antigen_records':len(target),
            'patients':len({r['patient_id'] for r in target if r['patient_id']}),
            'rows_without_resolved_patient':sum(not r['patient_id'] for r in target),
            'sequence_lengths':dict(Counter(len(r['peptide']) for r in target)),
            'outcome_projection':'labels are null; raw ELISpot/Response columns left unused',
            'qualification':'valuable vaccine-induced bulk-PBMC long-antigen assay dataset; not an individual class-I minimal-peptide/HLA validation set',
            'context_cautions':['Only de novo and amplified responses count as treatment responses in the source; stable pre-existing recognition is not generic non-immunogenicity.',
                                'Some graph/source-data outcome cells were viewed during sheet inventory; no model was fitted or tuned from them.']},
        'additional_canine_sources':[{'publication':'https://doi.org/10.18632/oncotarget.26927',
            'title':'A DNA telomerase vaccine for canine cancer immunotherapy',
            'finding':'Canine cancer PBMC data use peptide pools; the three individual restricted epitopes in Table 1 are tested in H2-Db/C57BL/6 mouse context, not DLA-restricted dog tumor T-cell evidence.',
            'eligible_for_canine_cancer_peptide_validation':False},
            {'publication':'https://doi.org/10.3389/fimmu.2026.1810955',
             'title':'Generation of functional canine TIL products for solid tumors',
             'finding':'Functional TIL/tumor-coculture work and author-available raw data; no reviewed individual mutant-peptide/DLA positive-negative panel.',
             'eligible_for_canine_cancer_peptide_validation':False}],
        'research_registry_unchanged':True,
        'next_step':'Reserve new source outcomes; settle the endpoint and patient/study overlap protocol before another model-development/confirmation cycle. Await requested complete panels and canine assay clarification.'}
    write_new(OUT/'ketelaars_candidate_features.json',{'source_sha256':file_hash(k),'records':records,'outcomes_joined':False})
    write_new(OUT/'tg4050_candidate_features.json',{'source_sha256':file_hash(t),'records':target,'outcomes_joined':False})
    write_new(OUT/'dataset_qualification.json',report)
    print(json.dumps({'ketelaars_rows':len(records),'ketelaars_patients':report['ketelaars2025']['patients'],
                     'ketelaars_contexts':report['ketelaars2025']['contexts'],
                     'tg4050_rows':len(target),'tg4050_patients':report['tg4050']['patients'],
                     'overlap_counts':{k:v.get('matching_rows_by_type',v.get('matching_rows')) for k,v in audits.items()}},indent=2))


if __name__=='__main__':main()
