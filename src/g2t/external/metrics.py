"""Prelocked missing-outcome handling and paired patient-level evaluation."""
from collections import defaultdict
import random

from ..evaluation import _metrics
from ..research.modeling import _calibration
from . import FORMAT


def top_coverage(rows, k):
    groups = defaultdict(list)
    for row in rows:
        groups[row["case_id"]].append(row)
    per_case = {}
    for subject, candidates in sorted(groups.items()):
        selected = sorted(candidates, key=lambda r: (-r["score"], r["candidate_id"]))[:k]
        hits = sum(r["label"] is True for r in selected)
        unknown = sum(r["label"] is None for r in selected)
        count = len(selected)
        per_case[subject] = {"selected": count, "assayed": count-unknown, "unknown": unknown,
                             "observed_positives": hits, "precision_bounds": [hits/count, (hits+unknown)/count]}
    count = sum(v["selected"] for v in per_case.values())
    unknown = sum(v["unknown"] for v in per_case.values())
    hits = sum(v["observed_positives"] for v in per_case.values())
    return {"selected": count, "assayed": count-unknown, "unknown": unknown, "observed_positives": hits,
            "precision_bounds": [hits/count, (hits+unknown)/count], "per_case": per_case}


def cluster_intervals(rows, pairs, config):
    import numpy as np
    k = config["top_k"]
    subjects = sorted({r["case_id"] for r in rows})
    if len(subjects) < 2:
        return {"available": False, "reason": "at least two assayed patient clusters required", "replicates": 0}
    groups = defaultdict(list)
    for r in rows:
        groups[r["case_id"]].append(r)
    pair_groups = {}
    for name, cohorts in pairs.items():
        indexed = []
        for cohort in cohorts:
            by_subject = defaultdict(list)
            for r in cohort:
                by_subject[r["case_id"]].append(r)
            indexed.append(by_subject)
        pair_groups[name] = indexed
    rng, samples, differences = random.Random(config["seed"]), defaultdict(list), defaultdict(list)
    keys = ("auroc", "average_precision", "macro_precision_at_k", "macro_recall_at_k")
    for _ in range(config["bootstrap_replicates"]):
        draw = rng.choices(subjects, k=len(subjects))
        def measured(indexed):
            selected = [{**r, "case_id": str(i)} for i, subject in enumerate(draw) for r in indexed[subject]]
            return _metrics(selected, k) if selected else None
        metric = measured(groups)
        for key in keys:
            if metric[key] is not None:
                samples[key].append(metric[key])
        for name, cohorts in pair_groups.items():
            left, right = map(measured, cohorts)
            for key in keys:
                if left is not None and right is not None and left[key] is not None and right[key] is not None:
                    differences[name + ":" + key].append(left[key]-right[key])
    def interval(values):
        return {"lower": float(np.percentile(values, 2.5)), "upper": float(np.percentile(values, 97.5)), "valid_replicates": len(values)}
    return {"available": True, "replicates": config["bootstrap_replicates"],
            "model_95_percentile_intervals": {k: interval(v) for k, v in samples.items()},
            "paired_model_minus_baseline_intervals": {k: interval(v) for k, v in differences.items()},
            "interpretation": "exploratory patient-cluster intervals; small cohorts and few positives can be unstable; no multiplicity adjustment"}


def summarize(frozen, plan, outcomes):
    config = plan["protocol"]
    rows = [{"case_id": r["subject_id"], "candidate_id": r["record_id"], "score": r["probability"],
             "label": outcomes[r["record_id"]]["label"]} for r in frozen["predictions"]]
    assayed = [r for r in rows if r["label"] is not None]
    result = {"format": FORMAT, "purpose": config["purpose"],
              "analysis_status": "software_rehearsal_only" if config["purpose"] == "software_rehearsal" else "research_assay_evaluation_not_clinically_validated",
              "all_candidate_count": len(rows), "assayed_count": len(assayed), "unknown_count": len(rows)-len(assayed),
              "assay_coverage": len(assayed)/len(rows), "missing_outcomes_policy": config["missing_outcomes"],
              "top_k": config["top_k"], "metrics_assayed_only": _metrics(assayed, config["top_k"]) if assayed else None,
              "full_cohort_top_k": top_coverage(rows, config["top_k"]),
              "calibration_assayed_only": _calibration(assayed) if assayed else None,
              "baselines": {}, "feature_qc": plan["feature_qc"], "model_refit": False,
              "external_validation_established": False, "clinical_readiness": "not established",
              "protocol_locked_before_this_outcome_access": True, "independent_blinding_attested": False,
              "warnings": plan["warnings"] + [
                  "Software checks are not experimental evidence or proof of patient benefit, safety, or manufacturing suitability.",
                  "Assayed-only ranking is a selected population; unknown labels are never negatives. Full-cohort top-k coverage is separate.",
                  "Top-k counts assay mutation units, not necessarily distinct peptide sequences. Ties use deterministic record IDs.",
                  "Artifact hashes and equivalence/identity declarations require independent scientific oversight; no automated pass/fail clinical claim."]}
    pairs = {}
    for name, feature in plan["baseline_definitions"].items():
        selected = [(row, p["features"][feature]) for row, p in zip(rows, frozen["predictions"])
                    if row["label"] is not None and p["features"][feature] is not None]
        if not selected:
            result["baselines"][name] = {"available": False, "reason": "no assayed rows with this baseline measurement", "feature": feature}
            continue
        paired = [r for r, _ in selected]
        sign = 1 if name == "expression" else -1
        baseline = [{**r, "score": sign*value} for r, value in selected]
        pairs[name] = (paired, baseline)
        result["baselines"][name] = {"available": True, "feature": feature,
                                    "assayed_coverage": len(selected)/len(assayed),
                                    "baseline_metrics": _metrics(baseline, config["top_k"]),
                                    "model_on_same_rows": _metrics(paired, config["top_k"])}
    result["patient_cluster_bootstrap"] = cluster_intervals(assayed, pairs, config)
    return result
