import argparse
import json
from pathlib import Path
from .review import freeze,evaluate,catalog


def main():
    p=argparse.ArgumentParser(description='Local provider-data audit and frozen-model reassessment')
    commands=p.add_subparsers(dest='command',required=True)
    q=commands.add_parser('freeze');q.add_argument('archive',type=Path);q.add_argument('env',type=Path);q.add_argument('output',type=Path)
    for name in ['evaluate','catalog']:
        q=commands.add_parser(name);q.add_argument('archive',type=Path);q.add_argument('output',type=Path)
    a=p.parse_args();result=freeze(a.archive,a.env,a.output) if a.command=='freeze' else (evaluate if a.command=='evaluate' else catalog)(a.archive,a.output)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':main()
