"""Descriptive sensitivity to repeated patient/peptide/HLA rows, never selection."""
from collections import defaultdict
import gzip,json
import numpy as np
import develop_assay_ranker_v04 as run
from g2t.independent.core import write_new

def evaluate(panel):
    rows=panel['rows'];groups=defaultdict(list)
    for i,r in enumerate(rows):groups[(r['patient'],r['peptide'],r['molecule'])].append(i)
    conflicts=[v for v in groups.values() if len({rows[i]['label'] for i in v})!=1]
    # Stable source-ID choice is independent of scores and labels.
    kept=sorted(min(v,key=lambda i:rows[i]['record_id']) for v in groups.values() if len({rows[i]['label'] for i in v})==1)
    unique=[rows[i] for i in kept];reports={}
    for name,values in panel['scores'].items():
        reports[name]={kind:run.scores(unique,np.asarray(p)[kept]) for kind,p in values.items()}
    return {'source_rows':len(rows),'unique_consistent_units':len(kept),
        'conflicting_units_excluded':len(conflicts),'duplicate_rows':len(rows)-len(groups),'reports':reports}

def main():
    with gzip.open(run.OUT/'secondary_predictions.json.gz','rt') as f:secondary=json.load(f)
    with gzip.open(run.OUT/'nested_predictions.json.gz','rt') as f:nested=json.load(f)
    nested={'rows':nested['rows'],'scores':{k:{'raw':nested[k]} for k in ['selected','el_baseline']}}
    result={'scope':'post-hoc unit sensitivity only; no refit or outcome-driven model selection',
        'rule':'unique patient/peptide/HLA; exclude conflicting-label groups; stable smallest record_id regardless of score/label',
        'nested':evaluate(nested),
        'secondary':{k:evaluate(v) for k,v in secondary.items() if k.endswith(':all_supported')}}
    write_new(run.OUT/'assay_unit_sensitivity.json',result)
    print(json.dumps({'nested_unique_units':result['nested']['unique_consistent_units'],
        'secondary':{k:{name:{t:r['average_precision'] for t,r in v.items()} for name,v in x['reports'].items()} for k,x in result['secondary'].items()}},indent=2))

if __name__=='__main__':main()
