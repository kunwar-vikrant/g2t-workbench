from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .benchmark import benchmark_pvac_reference
from .contracts import load_json
from .evaluation import evaluate_outcomes, freeze_assay_candidates, freeze_cohort
from .importers import import_pvacseq_aggregated
from .pipeline import analyze_payload
from .validation import ValidationError


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="g2t", description="Genome-to-Therapy research workbench")
    subparsers = parser.add_subparsers(dest="command", required=True)

    analyze = subparsers.add_parser("analyze", help="score candidates and construct a portfolio")
    analyze.add_argument("input", type=Path, help="case JSON file")
    analyze.add_argument("--output", type=Path, help="write result JSON to this path")
    analyze.add_argument("--max-candidates", type=int, default=10)
    analyze.add_argument("--evidence-dir", type=Path, help="operator-controlled artifact directory")

    serve = subparsers.add_parser("serve", help="launch the local API and researcher UI")
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--port", type=int, default=8787)
    serve.add_argument("--evidence-dir", type=Path)

    importer = subparsers.add_parser("import-pvacseq", help="convert a pVACseq aggregate report")
    importer.add_argument("aggregated_tsv", type=Path)
    importer.add_argument("metrics_json", type=Path)
    importer.add_argument("--output", type=Path, required=True)
    importer.add_argument("--case-id", default="HCC1395-REFERENCE")
    importer.add_argument("--manifest", type=Path, help="explicit case metadata; required except for the pinned reference")

    benchmark = subparsers.add_parser("benchmark-pvacseq", help="compare G2T ranking with pVAC reference tiers")
    benchmark.add_argument("input", type=Path, help="normalized payload created by import-pvacseq")
    benchmark.add_argument("--output", type=Path, required=True)

    freeze = subparsers.add_parser("freeze-cohort", help="lock predictions before joining experimental outcomes")
    freeze.add_argument("inputs", nargs="+", type=Path)
    freeze.add_argument("--development-case-ids", type=Path, required=True, help="JSON array of known development case IDs")
    freeze.add_argument("--top-k", type=int, default=10)
    freeze.add_argument("--output", type=Path, required=True, help="must not already exist")

    assay = subparsers.add_parser("freeze-assay", help="lock ranking for an incomplete experimental assay panel")
    assay.add_argument("input", type=Path)
    assay.add_argument("--assay-artifact", type=Path, required=True)
    assay.add_argument("--development-case-ids", type=Path, required=True)
    assay.add_argument("--top-k", type=int, default=10)
    assay.add_argument("--output", type=Path, required=True)

    evaluate = subparsers.add_parser("evaluate-outcomes", help="evaluate frozen predictions against experimental outcomes")
    evaluate.add_argument("frozen", type=Path)
    evaluate.add_argument("outcomes", type=Path)
    evaluate.add_argument("--assay-artifact", type=Path, required=True)
    evaluate.add_argument("--bootstrap-replicates", type=int, default=500)
    evaluate.add_argument("--output", type=Path, required=True)
    independent = subparsers.add_parser("independent", help="separate human peptide and canine binding experiments")
    independent.add_argument("arguments", nargs=argparse.REMAINDER)
    patient_linked = subparsers.add_parser("patient-linked", help="patient-grouped human model development and canine T-cell source audits")
    patient_linked.add_argument("arguments", nargs=argparse.REMAINDER)
    from .research.cli import configure
    configure(subparsers)
    from .external.cli import configure as configure_external
    configure_external(subparsers)
    return parser


def main(argv: list[str] | None = None) -> int:
    arguments = sys.argv[1:] if argv is None else argv
    if arguments and arguments[0] == "patient-linked":
        from .cohort_validation.__main__ import main as cohort_main
        cohort_main(arguments[1:])
        return 0
    if arguments and arguments[0] == "independent":
        from .independent.__main__ import main as independent_main
        independent_main(arguments[1:])
        return 0
    args = build_parser().parse_args(argv)
    if args.command == "external":
        from .external.cli import run
        return run(args)
    if args.command == "research":
        from .research.cli import run
        return run(args)
    if args.command == "serve":
        from .server import serve

        serve(args.host, args.port, evidence_root=args.evidence_dir)
        return 0
    if args.command == "import-pvacseq":
        try:
            payload = import_pvacseq_aggregated(
                args.aggregated_tsv,
                args.metrics_json,
                case_id=args.case_id,
                metadata=load_json(args.manifest.read_text()) if args.manifest else None,
            )
            args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        return 0
    if args.command in {"freeze-cohort", "freeze-assay", "evaluate-outcomes"}:
        try:
            if args.command in {"freeze-cohort", "freeze-assay"}:
                development = load_json(args.development_case_ids.read_text())
                if not isinstance(development, list) or any(not isinstance(item, str) for item in development):
                    raise ValidationError("development case IDs must be a JSON array of strings")
                if args.command == "freeze-cohort":
                    report = freeze_cohort([load_json(path.read_text()) for path in args.inputs],
                                           development_case_ids=development, top_k=args.top_k)
                else:
                    report = freeze_assay_candidates(load_json(args.input.read_text()), development_case_ids=development,
                                                     assay_artifact=args.assay_artifact, top_k=args.top_k)
                with args.output.open("x", encoding="utf-8") as handle:
                    json.dump(report, handle, indent=2, allow_nan=False)
                    handle.write("\n")
            else:
                report = evaluate_outcomes(load_json(args.frozen.read_text()), load_json(args.outcomes.read_text()),
                                           bootstrap_replicates=args.bootstrap_replicates, assay_artifact=args.assay_artifact)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        except (OSError, KeyError, TypeError, ValueError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        return 0
    if args.command == "benchmark-pvacseq":
        try:
            payload = load_json(args.input.read_text(encoding="utf-8"))
            report = benchmark_pvac_reference(payload)
            args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        return 0

    try:
        payload = load_json(args.input.read_text(encoding="utf-8"))
        result = analyze_payload(payload, max_candidates=args.max_candidates, evidence_root=args.evidence_dir)
    except (OSError, json.JSONDecodeError, KeyError, TypeError, ValidationError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    rendered = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    else:
        print(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
