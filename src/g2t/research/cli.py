from __future__ import annotations

import json
from pathlib import Path
import sqlite3
import sys

from ..contracts import ValidationError, load_json
from .registry import Registry


def configure(subparsers):
    parser = subparsers.add_parser("research", help="dataset registry and separate research-only model development")
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--output", type=Path, help="exclusive-create JSON export; cannot overwrite")
    actions = parser.add_subparsers(dest="research_action", required=True)
    register = actions.add_parser("register")
    register.add_argument("dataset", type=Path)
    register.add_argument("--source", type=Path, required=True)
    register.add_argument("--role", choices=("development", "inspected_evaluation", "sealed_test"), required=True)
    nci = actions.add_parser("import-nci", help="import pinned NCI Nmer data; sealed import does not extract labels")
    nci.add_argument("source", type=Path)
    nci.add_argument("--role", choices=("development", "sealed_test"), required=True)
    actions.add_parser("list")
    actions.add_parser("verify")
    audit = actions.add_parser("audit")
    audit.add_argument("left")
    audit.add_argument("right")
    plan = actions.add_parser("lock-plan")
    plan.add_argument("training_id")
    plan.add_argument("test_id")
    plan.add_argument("plan_id")
    train = actions.add_parser("train")
    train.add_argument("plan_id")
    train.add_argument("model_id")
    freeze = actions.add_parser("freeze-test")
    freeze.add_argument("model_id")
    freeze.add_argument("run_id")
    evaluate = actions.add_parser("evaluate-test")
    evaluate.add_argument("run_id")
    evaluate.add_argument("outcomes", type=Path)
    evaluate.add_argument("--source", type=Path, required=True)
    nci_eval = actions.add_parser("evaluate-nci")
    nci_eval.add_argument("run_id")
    nci_eval.add_argument("source", type=Path)
    show = actions.add_parser("show")
    show.add_argument("object_id")


def run(args):
    registry = None
    try:
        if args.output and args.output.exists():
            raise ValidationError("export path already exists; select a new path or use show to recover registered objects")
        registry = Registry(args.registry)
        action = args.research_action
        if action == "register":
            result = registry.register(load_json(args.dataset.read_text()), raw_artifact=args.source, role=args.role)
        elif action == "import-nci":
            from .nci import import_nci
            result = registry.register(import_nci(args.source, args.role), raw_artifact=args.source, role=args.role)
        elif action == "list":
            result = registry.list_datasets()
        elif action == "verify":
            result = registry.verify()
        elif action == "show":
            registry.verify()
            result = registry.get_object(args.object_id)
        elif action == "audit":
            from .overlap import audit_overlap
            registry.verify()
            result = audit_overlap(registry.dataset(args.left)[0], registry.dataset(args.right)[0])
        else:
            from .modeling import evaluate_test, freeze_test, lock_plan, train_model, _locked, _unrevealed
            if action == "lock-plan":
                result = lock_plan(registry, args.training_id, args.test_id, args.plan_id)
            elif action == "train":
                result = train_model(registry, args.plan_id, args.model_id)
            elif action == "freeze-test":
                result = freeze_test(registry, args.model_id, args.run_id)
            else:
                # Check the freeze and inspection status BEFORE the adapter opens outcomes.
                frozen = registry.get_object(args.run_id, "predictions")
                plan = _locked(registry, frozen["plan_id"])
                _unrevealed(registry, plan["test_id"])
                if action == "evaluate-nci":
                    from .nci import outcomes_nci
                    if frozen["test_id"] != "nci-nmer-test-v2-u1":
                        raise ValidationError("evaluate-nci only accepts the pinned NCI test dataset")
                    outcomes = outcomes_nci(args.source)
                else:
                    outcomes = load_json(args.outcomes.read_text())
                result = evaluate_test(registry, args.run_id, outcomes, args.source)
        rendered = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output:
            with args.output.open("x", encoding="utf-8") as stream:
                stream.write(rendered)
            print(f"Saved {args.output}")
        else:
            print(rendered, end="")
    except (OSError, ValueError, TypeError, KeyError, sqlite3.Error, ImportError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    finally:
        if registry is not None:
            registry.close()
    return 0
