"""Source/coverage/prior-exposure qualification, not a new accuracy estimate."""
from collections import Counter,defaultdict
import csv
import io
import json
from pathlib import Path
import zipfile

import openpyxl

from g2t.cohort_validation.data import target_features,COHORTS,SOURCE_URL
from g2t.independent.core import file_hash,write_new
from g2t.research.overlap import SequenceIndex

RAW=Path('work/patient_linked_validation_20261123')
OUT=Path('outputs/patient_linked_validation_20261123')


def main():
    rows=target_features(RAW/'neoguider_supplementary_data.zip')
    workbook=openpyxl.load_workbook(RAW/'muller_table_s1.xlsx',read_only=True,data_only=True)
    summary=[]
    for values in workbook['neo-peptides'].iter_rows(min_row=6,values_only=True):
        if values[2]=='HiTIDE':
            summary.append({'patient':'Muller-HiTIDE-test_'+str(values[0]),
                            'original_candidate_count':values[4],'original_tested_count':values[7]})
    if len(summary)!=11:raise ValueError('expected 11 source HiTIDE patient summaries')
    available=Counter(r['patient'] for r in rows if r['cohort']=='Muller-HiTIDE-test')
    for item in summary:item['exported_candidate_rows']=available[item['patient']]
    old=json.loads(Path('outputs/independent_validation_20261123/human_peptide_01/joined_outcomes.json').read_text())['rows']
    index=SequenceIndex(old);prior={}
    for cohort in COHORTS:
        counts=Counter();patients=set()
        for row in rows:
            if row['cohort']!=cohort:continue
            for name,indices in index.matches(row['peptide']).items():
                if indices:counts[name]+=1;patients.add(row['patient'])
        prior[cohort]={'sequence_match_rows_by_type':dict(counts),'patients_with_any_match':sorted(patients),
            'interpretation':'Prior CEDAR outputs were already inspected. Matches are exposure warnings, not proof of shared patients or independent new confirmation.'}
    urls={'neoguider_supplementary_data.zip':SOURCE_URL,
          'neoguider_supplementary_methods.pdf':'https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-025-01592-9/MediaObjects/13073_2025_1592_MOESM2_ESM.pdf',
          'canine_cspg4_source.html':'https://pmc.ncbi.nlm.nih.gov/articles/PMC8656093/',
          'canine_aav_fulltext.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13380433/fullTextXML'}
    for i in range(1,5):urls[f'muller_table_s{i}.xlsx']=f'https://ars.els-cdn.com/content/image/1-s2.0-S1074761323004065-mmc{i+1}.xlsx'
    sources=[{'file':name,'path':str((RAW/name).resolve()),'url':url,
              'sha256':file_hash(RAW/name),'bytes':(RAW/name).stat().st_size} for name,url in urls.items()]
    result={'sources':sources,'date':'2026-11-23','human_cohorts':{k:{**v,
        'available_rows':sum(r['cohort']==k for r in rows),'patients':len({r['patient'] for r in rows if r['cohort']==k})} for k,v in COHORTS.items()},
        'hitide_original_summary_comparison':summary,
        'coverage_warning':'Original summaries and reprocessed length-filtered ranked exports differ in scope. Do not treat these as a complete assay panel or calculate an unqualified capture rate.',
        'prior_cedar_exposure':prior,
        'excluded_known_studies':['NCI-train','NCI-test','TESLA: all previously used/inspected; excluded as new confirmation cohorts'],
        'failed_acquisitions':[{'source':'Original NeoRanking mutation/peptide Figshare links and public file API 41359212','status':'HTTP403; no data used'},
                               {'source':'EuropePMC XML for CSPG4, telomerase and NeoGuider','status':'HTTP500; accessible primary HTML/publisher files used instead'}],
        'licenses':['NeoGuider article/supplement: CC BY-NC-ND 4.0; originals retained; local research analysis; check terms before distributing adaptations.',
                    'Muller Immunity and CSPG4 manuscript: no separate raw-data redistribution grant verified here; keep local source and attribution.',
                    'AAV article: check original article license; no raw numeric assay release available publicly in reviewed source.'],
        'confirmation_status':'incomplete source coverage and prior-exposure warnings; not pristine, complete end-to-end independent confirmation'}
    write_new(OUT/'source_qualification.json',result)
    print(json.dumps({'cohorts':result['human_cohorts'],'hitide_original_candidate_rows':sum(r['original_candidate_count'] for r in summary),
                      'hitide_original_tested_rows':sum(r['original_tested_count'] for r in summary),
                      'prior_exposure':{k:v['sequence_match_rows_by_type'] for k,v in prior.items()}},indent=2))


if __name__=='__main__':main()
