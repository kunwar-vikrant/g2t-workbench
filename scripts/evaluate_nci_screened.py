"""Post-freeze outcome-schema amendment for the NCI source.

This does NOT change, refit, or regenerate the frozen model/predictions. The
original strict evaluator correctly refuses the mixed screened/unscreened file.
Outcome encoding and available-case analysis were amended after opening labels,
so results are exploratory, not fully prespecified or independently blinded.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
import random

from g2t.contracts import ValidationError
from g2t.evaluation import _metrics
from g2t.research.modeling import _calibration, _locked, _unrevealed
from g2t.research.nci import _rows
from g2t.research.registry import Registry, digest, file_digest


def summarize(predictions, outcomes, *, top_k=10, replicates=200, seed=20261016):
    import numpy as np
    if len(outcomes) != len(predictions) or {o["record_id"] for o in outcomes} != {p["record_id"] for p in predictions}:
        raise ValidationError("complete frozen prediction/outcome ID matching required")
    by_id = {o["record_id"]: o for o in outcomes}
    rows, all_rows, baseline = [], [], []
    for p in predictions:
        o = by_id[p["record_id"]]
        if any(p[k] != o[k] for k in ("subject_id", "peptide")) or (o["label"] is not None and type(o["label"]) is not bool):
            raise ValidationError("outcome sequence, subject, or label type mismatch")
        row = {"case_id": p["subject_id"], "candidate_id": p["record_id"], "score": p["probability"], "label": o["label"]}
        all_rows.append(row)
        if o["label"] is not None:
            rows.append(row)
            value = p["features"]["expression_decile"]
            if value is None:
                raise ValidationError("this amendment requires complete expression-decile baseline coverage of screened rows")
            baseline.append({**row, "score": value})
    if not rows:
        raise ValidationError("no experimentally annotated outcomes")
    groups = defaultdict(list)
    for row in all_rows:
        groups[row["case_id"]].append(row)
    coverage = {}
    for subject, cohort in sorted(groups.items()):
        top = sorted(cohort, key=lambda r: (-r["score"], r["candidate_id"]))[:top_k]
        unknown = sum(r["label"] is None for r in top)
        hits = sum(r["label"] is True for r in top)
        coverage[subject] = {"selected": len(top), "assayed": len(top)-unknown, "unknown": unknown,
                             "observed_positive_count": hits, "precision_bounds_no_imputation": [hits/len(top), (hits+unknown)/len(top)]}
    selected = sum(v["selected"] for v in coverage.values())
    unknown = sum(v["unknown"] for v in coverage.values())
    hits = sum(v["observed_positive_count"] for v in coverage.values())
    result = {"analysis_scope": "exploratory screened-only assay mutation-unit ranking; outcome-schema amendment after labels opened",
              "all_frozen_records": len(all_rows), "assayed_records": len(rows), "unassayed_records": len(all_rows)-len(rows),
              "assay_coverage": len(rows)/len(all_rows), "metrics_screened_only": _metrics(rows, top_k),
              "expression_baseline_screened_only": _metrics(baseline, top_k),
              "calibration_screened_only": _calibration(rows),
              "all_candidate_top_k_coverage": {"selected": selected, "assayed": selected-unknown,
                                                "unknown": unknown, "observed_positive_count": hits,
                                                "precision_bounds_no_imputation": [hits/selected, (hits+unknown)/selected],
                                                "per_case": coverage},
              "calibration_status": "assessed on screened source subset only; not a clinical probability or calibration validation across populations",
              "fully_prespecified": False, "independently_blinded": False, "clinical_readiness": "not established",
              "model_or_predictions_changed": False,
              "limitations": ["Original evaluator stopped before metrics because test outcome schema differs and contains unscreened rows.",
                              "Available-case analysis was added after outcome inspection; possible selection bias, not an untouched confirmatory result.",
                              "Unscreened outcomes remain null. Screened-only top-k is not the full unselected-cohort top-k.",
                              "Mutation-window recognition is not individual peptide immunogenicity, vaccine response, tumor shrinkage, safety, or survival.",
                              "Identical sequences at distinct source variants count as distinct mutation assay units.",
                              "Same-study selected patients, expression-balanced development negatives, source-specific deciles, no HLA or presentation inputs.",
                              "Local hashes and one-shot API controls do not prove independent blinding or resolve unknown patient aliases.",
                              "Whole-window matching can miss shared embedded minimal peptides. Binding/presentation baseline comparison unavailable.",
                              "Patient-cluster intervals are exploratory, 200 replicates, and do not correct for multiple comparisons."]}
    names = ("auroc", "average_precision", "macro_precision_at_k", "macro_recall_at_k")
    samples, differences = defaultdict(list), defaultdict(list)
    indexed, base_indexed = defaultdict(list), defaultdict(list)
    for row in rows:
        indexed[row["case_id"]].append(row)
    for row in baseline:
        base_indexed[row["case_id"]].append(row)
    subjects, rng = sorted(indexed), random.Random(seed)
    for _ in range(replicates):
        draw = rng.choices(subjects, k=len(subjects))
        model_sample = [{**r, "case_id": str(i)} for i, s in enumerate(draw) for r in indexed[s]]
        base_sample = [{**r, "case_id": str(i)} for i, s in enumerate(draw) for r in base_indexed[s]]
        model_metric, base_metric = _metrics(model_sample, top_k), _metrics(base_sample, top_k)
        for name in names:
            if model_metric[name] is not None:
                samples[name].append(model_metric[name])
            if model_metric[name] is not None and base_metric[name] is not None:
                differences[name].append(model_metric[name]-base_metric[name])
    def interval(values):
        return {"lower": float(np.percentile(values, 2.5)), "upper": float(np.percentile(values, 97.5)), "valid_replicates": len(values)}
    result["patient_cluster_bootstrap_95_intervals"] = {k: interval(v) for k, v in samples.items()}
    result["paired_model_minus_expression_95_intervals"] = {k: interval(v) for k, v in differences.items()}
    result["bootstrap_replicates"] = replicates
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValidationError("output already exists; recover the registered report using research show")
    registry = Registry(args.registry)
    try:
        frozen = registry.get_object(args.run_id, "predictions")
        plan = _locked(registry, frozen["plan_id"])
        _unrevealed(registry, frozen["test_id"])
        test, _ = registry.dataset(frozen["test_id"])
        if frozen["test_id"] != "nci-nmer-test-v2-u1" or digest(test) != frozen["test_digest"]:
            raise ValidationError("only original pinned NCI test features supported")
        if digest(registry.get_object(frozen["model_id"], "model")) != frozen["model_digest"] or digest(plan) != frozen["plan_digest"]:
            raise ValidationError("model/plan changed after freezing")
        if file_digest(args.source) != frozen["source_sha256"]:
            raise ValidationError("source digest mismatch")
        amendment = {"reason": "Original strict adapter refused numeric test labels and unscreened rows. Labels were opened during diagnosis; all later analysis is exploratory.",
                     "mapping": {"1": True, "0": False, "unscreened": None},
                     "population": "all frozen predictions retained; metrics only on source-screened rows; unassayed top-k coverage and bounds separately reported",
                     "frozen_prediction_digest": digest(frozen), "original_protocol_digest": digest(plan),
                     "frozen_model_digest": frozen["model_digest"], "amendment_code_sha256": file_digest(Path(__file__)),
                     "post_outcome_inspection": True, "model_refit_or_tuning": False,
                     "encoding_evidence": "Pinned source Screening Status explicitly uses 1/0/unscreened; 46 positive rows agrees with publication's 46 test neoepitopes. https://doi.org/10.1038/s43018-021-00197-6"}
        registry.put_object(args.run_id + "-amendment", "amendment", amendment)
        outcomes = []
        for line, row in _rows(args.source, "sealed_test"):
            status = row["Screening Status"].strip()
            if status not in amendment["mapping"]:
                raise ValidationError("unexpected amended outcome encoding")
            outcomes.append({"record_id": f"nci-row-{line:06d}", "subject_id": "NCI-" + row["ID"].strip(),
                             "peptide": row["Mut Epitope"].strip(), "label": amendment["mapping"][status]})
        if len(outcomes) != len(test["records"]):
            raise ValidationError("complete source outcome coverage required")
        registry.reveal_once(frozen["test_id"], args.run_id, outcomes)
        report = summarize(frozen["predictions"], outcomes, top_k=plan["top_k"], replicates=plan["bootstrap_replicates"], seed=plan["seed"])
        report.update(run_id=args.run_id, source_sha256=file_digest(args.source),
                      frozen_prediction_digest=digest(frozen), amendment=amendment)
        registry.put_object(args.run_id + "-screened-evaluation", "evaluation", report)
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")
        print(f"Saved {args.output}")
    finally:
        registry.close()


if __name__ == "__main__":
    main()
