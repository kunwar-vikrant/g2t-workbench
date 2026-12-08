"""Reproduce the inspected-data experiment in a new directory; never resets exposure."""
import argparse
import json
from pathlib import Path
import prepare_assay_development as data
import develop_assay_ranker_v04 as run
import verify_assay_development_v04 as verify
from g2t.independent.core import write_new

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phase',choices=['develop','secondary','verify'])
    p.add_argument('--output',type=Path,default=data.OUT)
    a=p.parse_args();original=data.OUT
    if a.phase=='develop' and a.output.resolve()!=original.resolve():
        if a.output.exists() and any(a.output.iterdir()):raise ValueError('new reproduction output must be empty')
        a.output.mkdir(parents=True,exist_ok=True)
        manifest=json.loads((original/'cache_manifest.json').read_text())
        write_new(a.output/'cache_manifest.json',manifest)
    data.OUT=run.OUT=verify.OUT=a.output
    {'develop':run.develop,'secondary':run.secondary,'verify':verify.main}[a.phase]()

if __name__=='__main__':main()
