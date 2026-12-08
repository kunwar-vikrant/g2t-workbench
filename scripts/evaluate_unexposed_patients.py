"""Pre-record a prior-exposure-free patient subset before local test decoding."""
import argparse
import json
from pathlib import Path

from g2t.independent.core import digest,file_hash,metrics,write_new
from g2t.cohort_validation.experiment import bootstrap,topk_bounds,patient_ap

ROOT=Path('outputs/patient_linked_validation_20261123')
RUN=ROOT/'human_model_02'


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('phase',choices=['prepare','evaluate']);args=p.parse_args()
    if args.phase=='prepare':
        if (RUN/'outcome_access.json').exists():raise ValueError('test outcomes already decoded; cannot create a new pre-outcome subset plan')
        qualification=json.loads((ROOT/'source_qualification.json').read_text())
        predictions=json.loads((RUN/'predictions.json').read_text())
        prior=set(qualification['prior_cedar_exposure']['Muller-HiTIDE-test']['patients_with_any_match'])
        all_patients={r['patient'] for r in predictions['rows'] if r['cohort']=='Muller-HiTIDE-test'}
        included=sorted(all_patients-prior)
        plan={'subset_id':'hitide-no-detected-prior-cedar-match','included_patients':included,
              'excluded_patients':sorted(prior),'qualification_sha256':file_hash(ROOT/'source_qualification.json'),
              'freeze_sha256':file_hash(RUN/'freeze.json'),'script_sha256':file_hash(__file__),
              'rule':'entire patient excluded if ANY available peptide has an exact, one-edit or I/L-equivalent match to previously inspected CEDAR records; independent of new individual outcomes',
              'timing':'defined after development-only model selection and prediction freeze, before local external outcome decoding',
              'limit':'No detected match is not proof of universal patient or study independence. Source top1000 truncation remains. This is a prespecified secondary subset, not a replacement primary cohort.'}
        if not included:raise ValueError('no unexposed patients')
        write_new(ROOT/'unexposed_subset_plan.json',plan)
        print(json.dumps(plan,indent=2));return
    plan=json.loads((ROOT/'unexposed_subset_plan.json').read_text())
    for actual,expected in [(file_hash(__file__),plan['script_sha256']),(file_hash(RUN/'freeze.json'),plan['freeze_sha256']),
                            (file_hash(ROOT/'source_qualification.json'),plan['qualification_sha256'])]:
        if actual!=expected:raise ValueError('subset plan source/code/freeze changed')
    saved=json.loads((RUN/'predictions.json').read_text());joined=json.loads((RUN/'joined_outcomes.json').read_text())['rows']
    ids={r['record_id']:i for i,r in enumerate(saved['rows'])}
    rows=[r for r in joined if r['patient'] in plan['included_patients']]
    known=[r for r in rows if r['label'] is not None];result={}
    for name in saved['scores']:
        model={}
        for key in ['raw','calibrated']:
            scores=[saved['scores'][name][key][ids[r['record_id']]] for r in rows]
            model[key]=metrics([{**r,'score':v} for r,v in zip(rows,scores)])
        scores=[saved['scores'][name]['raw'][ids[r['record_id']]] for r in rows]
        model['top10']=topk_bounds(rows,scores)
        model['macro_patient_ap_assayed']=patient_ap(known,[saved['scores'][name]['raw'][ids[r['record_id']]] for r in known])
        result[name]=model
    report={'plan_sha256':file_hash(ROOT/'unexposed_subset_plan.json'),'patients':plan['included_patients'],
            'available_rows':len(rows),'assayed_rows':len(known),'unknown_rows':len(rows)-len(known),'models':result,
            'uncertainty':bootstrap(known,[saved['scores']['selected']['raw'][ids[r['record_id']]] for r in known],
                                   [saved['scores']['baseline']['raw'][ids[r['record_id']]] for r in known]),
            'status':'secondary conditional patient-linked subset without detected prior CEDAR sequence exposure',
            'complete_panel_validation':False,'clinical_validation':False}
    write_new(ROOT/'unexposed_subset_evaluation.json',report)
    print(json.dumps({'patients':len(plan['included_patients']),'assayed_rows':len(known),'selected':result['selected']['raw']},indent=2))


if __name__=='__main__':main()
