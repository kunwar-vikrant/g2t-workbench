"""Retrieve the recorded public artifacts; reject changed bytes, never overwrite."""
import argparse
import json
from pathlib import Path
import urllib.request
from g2t.independent.core import file_hash
from g2t.cohort_validation.data import TRAIN_HASH


def fetch(url,path,sha,cap):
    if path.exists():
        if file_hash(path)!=sha:raise ValueError('existing file differs from reviewed source: '+str(path))
        return
    path.parent.mkdir(parents=True,exist_ok=True);partial=path.with_suffix(path.suffix+'.partial')
    request=urllib.request.Request(url,headers={'User-Agent':'G2T-patient-linked-research/1'})
    with urllib.request.urlopen(request,timeout=50) as response,partial.open('xb') as stream:
        total=0
        for block in iter(lambda:response.read(1024*1024),b''):
            total+=len(block)
            if total>cap:raise ValueError('download exceeds recorded cap')
            stream.write(block)
    if file_hash(partial)!=sha:raise ValueError('source bytes changed; fresh review required: '+str(path))
    partial.rename(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,default=Path('outputs/patient_linked_validation_20261123/source_qualification.json'))
    p.add_argument('--human-only',action='store_true',help='fetch human data tables and training archive only')
    p.add_argument('--root',type=Path,default=Path('work/patient_linked_validation_20261123'));args=p.parse_args()
    manifest=json.loads(args.manifest.read_text())
    count=0
    for spec in manifest['sources']:
        if args.human_only and spec['file']!='neoguider_supplementary_data.zip' and not spec['file'].startswith('muller_table_'):continue
        fetch(spec['url'],args.root/spec['file'],spec['sha256'],max(2*spec['bytes'],1_000_000))
        count+=1
    fetch('https://raw.githubusercontent.com/SRHgroup/IMPROVE_paper/main/data.zip',
          Path('work/independent_validation_20261123/improve_data.zip'),TRAIN_HASH,120_000_000)
    print(f'All {count} selected source artifacts and original training archive verified.')


if __name__=='__main__':main()
