import argparse
import json
from pathlib import Path


def main(argv=None):
    p=argparse.ArgumentParser(description='Separate patient-linked research validation; no clinical promotion')
    commands=p.add_subparsers(dest='command',required=True)
    q=commands.add_parser('freeze');q.add_argument('training',type=Path);q.add_argument('target',type=Path);q.add_argument('output',type=Path)
    q=commands.add_parser('evaluate');q.add_argument('target',type=Path);q.add_argument('output',type=Path)
    q=commands.add_parser('canine-audit');q.add_argument('cspg4_html',type=Path);q.add_argument('aav_xml',type=Path);q.add_argument('output',type=Path)
    args=p.parse_args(argv)
    if args.command=='freeze':
        from .experiment import freeze
        result=freeze(args.training,args.target,args.output)
    elif args.command=='evaluate':
        from .experiment import evaluate
        result=evaluate(args.target,args.output)
    else:
        from .canine import audit
        result=audit(args.cspg4_html,args.aav_xml,args.output)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':main()
