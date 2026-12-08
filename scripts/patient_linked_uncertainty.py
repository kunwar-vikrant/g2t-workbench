"""Absolute patient-bootstrap uncertainty; never tune models from this output."""
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score,average_precision_score,brier_score_loss
from g2t.independent.core import write_new

ROOT=Path('outputs/patient_linked_validation_20261123')


def main():
    saved=json.loads((ROOT/'human_model_02/predictions.json').read_text())
    rows=json.loads((ROOT/'human_model_02/joined_outcomes.json').read_text())['rows']
    clean=set(json.loads((ROOT/'unexposed_subset_plan.json').read_text())['included_patients'])
    reports={}
    for name,allowed in [('available_HiTIDE',None),('secondary_unexposed_patients',clean)]:
        idx=[i for i,r in enumerate(rows) if r['cohort']=='Muller-HiTIDE-test' and r['label'] is not None
             and (allowed is None or r['patient'] in allowed)]
        groups=defaultdict(list)
        for local,i in enumerate(idx):groups[rows[i]['patient']].append(local)
        buckets=list(groups.values());y=np.asarray([rows[i]['label'] for i in idx],dtype=int)
        scores=np.asarray([saved['scores']['selected']['raw'][i] for i in idx]);rng=np.random.default_rng(9023)
        values={k:[] for k in ['auroc','average_precision','brier']}
        for _ in range(1000):
            chosen=[i for j in rng.integers(0,len(buckets),len(buckets)) for i in buckets[j]]
            if len(set(y[chosen]))<2:continue
            for key,fn in [('auroc',roc_auc_score),('average_precision',average_precision_score),('brier',brier_score_loss)]:
                values[key].append(float(fn(y[chosen],scores[chosen])))
        reports[name]={'patients':len(groups),'assayed_rows':len(idx),'replicates':1000,'seed':9023,
            'percentile_95':{k:{'interval':np.quantile(v,[.025,.975]).tolist(),'usable_replicates':len(v)} for k,v in values.items()},
            'limitation':'Conditional on truncated published candidate exports. Few patient clusters and heterogeneous assays limit inference; no clinical benefit claim.'}
    write_new(ROOT/'absolute_uncertainty.json',reports);print(json.dumps(reports,indent=2))


if __name__=='__main__':main()
