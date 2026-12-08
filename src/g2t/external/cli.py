import json
from pathlib import Path
import sqlite3
import sys

from ..contracts import ValidationError, load_json
from ..research.registry import Registry


def configure(subparsers):
    parser = subparsers.add_parser("external", help="apply a saved model to a new cohort without retraining")
    parser.add_argument("--registry", required=True, type=Path)
    parser.add_argument("--output", type=Path, help="exclusive-create JSON export")
    parser.add_argument("--html", type=Path, help="exclusive-create readable HTML report for evaluate/show")
    actions = parser.add_subparsers(dest="external_action", required=True)
    for action in ("audit", "lock"):
        command = actions.add_parser(action)
        command.add_argument("model_id")
        command.add_argument("test_id")
        command.add_argument("--protocol", required=True, type=Path)
        if action == "lock":
            command.add_argument("protocol_id")
    command = actions.add_parser("freeze")
    command.add_argument("protocol_id")
    command.add_argument("run_id")
    command = actions.add_parser("evaluate")
    command.add_argument("run_id")
    command.add_argument("--outcomes", required=True, type=Path)
    command = actions.add_parser("show")
    command.add_argument("object_id")


def run(args):
    registry = None
    try:
        exports = [p for p in (args.output, args.html) if p is not None]
        if len({p.resolve() for p in exports}) != len(exports):
            raise ValidationError("JSON and HTML destinations must differ")
        for path in exports:
            if path.exists() or not path.parent.is_dir():
                raise ValidationError("export already exists or parent directory is missing")
        if args.html and args.external_action not in {"evaluate", "show"}:
            raise ValidationError("HTML is supported only for evaluation reports")
        from .runner import audit, lock, freeze, evaluate, verify_report_artifact
        registry = Registry(args.registry)
        action = args.external_action
        if action in {"audit", "lock"}:
            protocol = load_json(args.protocol.read_text(encoding="utf-8"))
            if action == "audit":
                report = audit(registry, args.model_id, args.test_id, protocol)
            else:
                report = lock(registry, args.model_id, args.test_id, args.protocol_id, protocol)
        elif action == "freeze":
            report = freeze(registry, args.protocol_id, args.run_id)
        elif action == "evaluate":
            # The evaluator owns outcome access and marks the cohort inspected
            # before decoding labels, including failed parses/mismatches.
            report = evaluate(registry, args.run_id, args.outcomes)
        else:
            registry.verify()
            report = registry.get_object(args.object_id)
            verify_report_artifact(registry, report)
        rendered_html = None
        if args.html:
            if not isinstance(report, dict) or "metrics_assayed_only" not in report:
                raise ValidationError("requested object is not an external evaluation report")
            from .report import render_html
            rendered_html = render_html(report)
        if args.output:
            with args.output.open("x", encoding="utf-8") as stream:
                json.dump(report, stream, indent=2, allow_nan=False)
                stream.write("\n")
            print(f"Saved {args.output}")
        elif not args.html:
            print(json.dumps(report, indent=2, allow_nan=False))
        if args.html:
            with args.html.open("x", encoding="utf-8") as stream:
                stream.write(rendered_html)
            print(f"Saved {args.html}")
        return 2 if action == "audit" and report["blockers"] else 0
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error, ImportError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    finally:
        if registry is not None:
            registry.close()
