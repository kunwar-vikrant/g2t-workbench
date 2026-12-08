"""Guarded entry point: used confirmation data cannot become fresh tests again."""
import argparse
from datetime import datetime,timezone
import json
from pathlib import Path

from g2t.independent.core import file_hash,write_new
import train_assay_ranker as run

EXPOSURE=Path('outputs/research_outreach_20261123/reserve_outcome_access.json')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reproduction',action='store_true',help='explicitly acknowledge that confirmation outcomes are already inspected')
    sub=p.add_subparsers(dest='phase',required=True)
    q=sub.add_parser('freeze');q.add_argument('archive',type=Path);q.add_argument('output',type=Path)
    q=sub.add_parser('evaluate');q.add_argument('output',type=Path)
    a=p.parse_args()
    if EXPOSURE.exists() and not a.reproduction:
        raise ValueError('These reserved outcomes were already accessed. Use new confirmation data, or --reproduction for numerical replay without a fresh-validation claim.')
    if a.phase=='freeze':result=run.freeze(a.archive,a.output)
    else:
        frozen=json.loads((a.output/'freeze.json').read_text())
        if frozen['code_hash']!=run.fingerprint():raise ValueError('analytical code changed')
        entry={'created_utc':datetime.now(timezone.utc).isoformat(),'source_sha256':file_hash(run.TEST_XLSX),
               'reserve_plan_sha256':file_hash(run.RESERVE),'model_freeze_sha256':file_hash(a.output/'freeze.json'),
               'wrapper_sha256':file_hash(__file__),'run':str(a.output),
               'status':'reserved response labels are now used/inspected; not an untouched future test',
               'scope':'local trusted-operator record, not an external attestation of blinding'}
        if not EXPOSURE.exists():write_new(EXPOSURE,entry)
        else:write_new(a.output/'reproduction_exposure.json',entry)
        result=run.evaluate(a.output)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':main()
