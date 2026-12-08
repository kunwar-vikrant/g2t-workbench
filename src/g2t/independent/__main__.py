"""Run: python -m g2t.independent --help (modeling dependencies required)."""
import argparse
import json
from pathlib import Path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("human-freeze", "human-evaluate", "canine-audit"):
        p = sub.add_parser(name)
        p.add_argument("archive", type=Path)
        p.add_argument("output", type=Path)
    p = sub.add_parser("canine-evaluate")
    p.add_argument("dataset", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("output", type=Path)
    args = parser.parse_args(argv)
    if args.command.startswith("human"):
        from .human import freeze, evaluate
        result = (freeze if args.command == "human-freeze" else evaluate)(args.archive,args.output)
    elif args.command == "canine-audit":
        from .canine import audit
        result = audit(args.archive,args.output)
    else:
        from .canine import evaluate_scores
        result = evaluate_scores(args.dataset,args.predictions,args.output)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
