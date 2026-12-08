"""Diagnose completed AG2 pilots and test patient-held-out top-ten reweighting."""

import argparse
from collections import Counter, defaultdict
import importlib.metadata
import math
from pathlib import Path
import sys

import numpy as np
from scipy.special import logit
from scipy.stats import spearmanr

import alphagenome2_pilot as neo
import alphagenome2_improve_pilot as bladder
from alphagenome2_pilot import save

sys.path.insert(0, str(neo.ROOT / "src"))
from g2t.research.overlap import SequenceIndex


OUT = neo.ROOT / "outputs/ag2_failure_and_rna_reweight_20261125"
RNA_GRID = (1.0, .5, 2.0, .25, 4.0, .125, 8.0, 0.0)
AG2_GRID = (0.0, .1, -.1, .25, -.25, .5, -.5, 1.0, -1.0, 2.0, -2.0)


def cohorts():
    neo.verify_inputs()
    bladder.verify()
    neo_rows = neo.baseline_records()
    manifest = neo.compare.load(neo.OUT / "prediction_manifest.json")
    for row in neo_rows:
        row["ag2_feature"] = manifest[row["gene"]]["value"]
        row["cohort"] = "neostim"
    bladder_rows = neo.compare.load(bladder.WORK / "complete_features.json")
    weights = neo.compare.models()
    for row in bladder_rows:
        row["ag2_feature"] = row["mutation_rna_effect"]
        row["cohort"] = "bladder"
        row["scores"] = neo.compare.rank_scores(weights, row["el_percentile"], row["measured_rna_tpm"])
    return {
        "neostim": {"rows": neo_rows, "calls": neo.assay_calls(neo_rows), "study": neo.STUDY},
        "bladder": {"rows": bladder_rows, "calls": bladder.calls(bladder_rows), "study": bladder.STUDY},
    }


def terms(row):
    model = neo.compare.models()["challenger"]
    raw = (math.log10(row["el_percentile"] + .001), math.log1p(row["measured_rna_tpm"]))
    transformed = [min(max(v, lo), hi) for v, lo, hi in zip(raw, model["lower"], model["upper"])]
    return tuple(model["coef"][i] * (transformed[i] - model["mean"][i]) / model["scale"][i] for i in range(2))


def scored_rows(rows):
    """Normalize AG2 within a candidate panel without any assay labels."""
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["cohort"], row["patient"]].append(row)
    result = []
    for group in grouped.values():
        values = np.array([r["ag2_feature"] for r in group])
        mean, scale = float(values.mean()), float(values.std()) or 1.0
        for row in group:
            el, rna = terms(row)
            result.append({**row, "el_term": el, "rna_term": rna,
                           "base_logit": float(logit(row["scores"]["challenger"])),
                           "ag2_z": (row["ag2_feature"] - mean) / scale})
    return result


def top(rows, study, family, parameter):
    def order(row):
        if family == "rna":
            score = row["base_logit"] + (parameter - 1) * row["rna_term"]
        else:
            score = row["base_logit"] + parameter * row["ag2_z"]
        tie = neo.compare.sha(neo.compare.canonical(
            ["g2t-blinded-v1", study, row["patient"], row["unit_ref"]]))
        return -score, tie, row["unit_ref"]
    return sorted(rows, key=order)[:10]


def purge(training, heldout):
    reference = [{"peptide": r["peptide"].replace("I", "L")} for r in heldout]
    index = SequenceIndex(reference)
    subjects = {(r["cohort"], r["patient"]) for r in heldout}
    variants = {bladder.variant_key(r) for r in heldout if "position" in r}
    retained, reasons = [], Counter()
    for row in training:
        if (row["cohort"], row["patient"]) in subjects:
            reasons["patient"] += 1
        elif "position" in row and bladder.variant_key(row) in variants:
            reasons["same_DNA_variant"] += 1
        elif any(index.matches(row["peptide"].replace("I", "L")).values()):
            reasons["exact_one_edit_or_IL_sequence"] += 1
        else:
            retained.append(row)
    return retained, dict(reasons)


def select(rows, calls, study, family):
    """Select one discrete coefficient solely from other patients' top-ten hits."""
    grid = RNA_GRID if family == "rna" else AG2_GRID
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["patient"]].append(row)
    groups = [group for group in grouped.values() if len(group) >= 10]
    if not groups:
        raise ValueError("No training patient retains ten candidates")
    objective = []
    for parameter in grid:
        hits = [sum(calls[r["unit_ref"]] == "positive" for r in top(group, study, family, parameter)) for group in groups]
        objective.append(float(np.mean(hits)))
    chosen_index = max(range(len(grid)), key=lambda i: (objective[i], -i))
    return grid[chosen_index], {"parameters": list(grid), "training_mean_hits10": objective,
                                "patients": len(groups), "rows": len(rows)}


def gain(selected, baseline, calls):
    new_only, old_only = selected - baseline, baseline - selected
    confirmed = sum(calls[u] == "positive" for u in new_only) - sum(calls[u] == "positive" for u in old_only)
    return {"confirmed": confirmed,
            "low": confirmed - sum(calls[u] not in neo.compare.INTERPRETABLE for u in old_only),
            "high": confirmed + sum(calls[u] not in neo.compare.INTERPRETABLE for u in new_only)}


def summarize(folds):
    gains = [f["gain"]["confirmed"] for f in folds]
    bootstrap = np.random.default_rng(20261125).choice(gains, size=(10000, len(gains)), replace=True).mean(axis=1)
    return {
        "patients": len(folds), "nominations_per_arm": 10 * len(folds),
        "baseline_calls": dict(sum((Counter(f["baseline_calls"]) for f in folds), Counter())),
        "challenger_calls": dict(sum((Counter(f["challenger_calls"]) for f in folds), Counter())),
        "extra_confirmed_hits": sum(gains),
        "patient_better_tied_worse": [sum(g > 0 for g in gains), sum(g == 0 for g in gains), sum(g < 0 for g in gains)],
        "descriptive_paired_patient_mean_gain_95": np.quantile(bootstrap, [.025, .975]).tolist(),
        "gain_bounds": [sum(f["gain"]["low"] for f in folds), sum(f["gain"]["high"] for f in folds)],
        "per_patient": folds,
    }


def diagnose():
    data = cohorts()
    report = {"scope": "Post-result diagnosis on previously inspected data; mechanistic explanations remain hypotheses", "cohorts": {}}
    model = neo.compare.models()["challenger"]
    for name, case in data.items():
        rows, calls = case["rows"], case["calls"]
        previous = neo.compare.load((neo.OUT if name == "neostim" else bladder.OUT) / "evaluation.json")
        fits = previous["per_patient"]
        details = []
        for fold in fits:
            patient = fold["patient"]
            test = [r for r in rows if r["patient"] == patient]
            if name == "neostim":
                held = {r["peptide"].replace("I", "L") for r in test}
                training = [r for r in rows if r["patient"] != patient
                            and r["peptide"].replace("I", "L") not in held
                            and calls[r["unit_ref"]] in neo.compare.INTERPRETABLE]
                mean = float(np.mean([r["ag2_feature"] for r in training]))
                scale = float(np.std([r["ag2_feature"] for r in training])) or 1.0
                intercept, coefficient = fold["fit"]
            else:
                nested = neo.compare.load(bladder.OUT / "nested_evaluation.json")
                entry = next(r for r in nested["per_patient"] if r["patient"] == patient)
                mean, scale = entry["fit"]["mean"], entry["fit"]["scale"]
                intercept, coefficient = entry["fit"]["coef"]
            contributions = [coefficient * (r["ag2_feature"] - mean) / scale for r in test]
            ordered = sorted([float(logit(r["scores"]["challenger"])) for r in test], reverse=True)
            details.append({"patient": patient, "AG2_coefficient": coefficient,
                            "AG2_score_contribution_range": max(contributions) - min(contributions),
                            "baseline_rank10_rank11_logit_gap": ordered[9] - ordered[10] if len(ordered) > 10 else None,
                            "candidate_count": len(test),
                            "confirmed_positives_in_panel": sum(calls[r["unit_ref"]] == "positive" for r in test)})
        raw = np.array([r["ag2_feature"] for r in rows])
        rho = spearmanr(raw, [r["measured_rna_tpm"] for r in rows]).statistic
        report["cohorts"][name] = {
            "patients": len(details), "candidates": len(rows), "all_candidate_calls": dict(Counter(calls.values())),
            "zero_AG2_coefficient_folds": sum(abs(r["AG2_coefficient"]) < 1e-10 for r in details),
            "AG2_feature_quantiles": np.quantile(raw, [0, .01, .5, .99, 1]).tolist(),
            "AG2_vs_measured_RNA_spearman_descriptive_only": float(rho) if math.isfinite(rho) else None,
            "EL_rank_quantiles": np.quantile([r["el_percentile"] for r in rows], [0, .5, .99, 1]).tolist(),
            "RNA_above_frozen_clip_count": sum(math.log1p(r["measured_rna_tpm"]) > model["upper"][1] for r in rows),
            "patients_with_no_top10_selection_freedom": sum(r["candidate_count"] == 10 for r in details),
            "oracle_maximum_confirmed_top10_hits": sum(min(10, r["confirmed_positives_in_panel"]) for r in details),
            "per_patient": details,
        }
    report["findings"] = [
        "The original addition constrained AG2 coefficients to be nonnegative. The nested bladder model assigned exactly zero in 23 of 24 outer folds.",
        "NEO-STIM fits assigned small coefficients under a mean-logistic-loss plus L2 penalty that also penalized the intercept.",
        "Intercept changes cannot alter within-patient rankings. The original fit/selection objective was probability loss rather than hits at ten.",
        "Both original RNA models were retained unchanged; predicted reference activity and mutation RNA effects were tested as additional features.",
        "Regulatory RNA prediction and T-cell recognition measure different stages of the biology. These data cannot distinguish biological redundancy from assay/domain limitations.",
    ]
    save(OUT / "failure_audit.json", report)
    print({name: {k: c[k] for k in ("patients", "candidates", "zero_AG2_coefficient_folds")} for name, c in report["cohorts"].items()})


def freeze():
    OUT.mkdir(exist_ok=True)
    plan = {
        "scope": "Exploratory diagnosis and reanalysis of reused public cohorts; no fresh or prospective validation",
        "primary_next_improvement": "Retune only the relative contribution of measured RNA to the existing frozen EL/RNA rank score for hits at ten",
        "RNA_grid_in_tie_preference_order": list(RNA_GRID),
        "selection": "Largest mean confirmed hits at ten on training patients; fixed grid order resolves ties and retains the existing model on an objective tie",
        "primary_transfer": "Select RNA multiplier on bladder patients after purging every NEO-STIM sequence family; lock it before accessing transfer outcomes; test on seven NEO-STIM patients",
        "secondary": "Leave-one-patient-out local RNA retuning separately in both cohorts; each held-out patient's labels excluded from multiplier selection",
        "AG2_diagnostic": "Remove sign constraint and tune signed AG2 score multiplier for hits at ten, separately within each cohort. AG2 z scores use feature-only within-patient normalization.",
        "AG2_grid_in_tie_preference_order": list(AG2_GRID),
        "purging": "Patient identity, exact and one-edit peptides after I/L canonicalization, plus identical DNA variants when coordinates are available",
        "candidate_pool": "Same 4850 bladder and 177 NEO-STIM candidate units as completed AG2 pilots; no outcome-driven candidate exclusion",
        "frozen_components": "Original v04 coefficients, feature transformations, clipping, and nomination tie rules",
        "statistics": "Paired patient hit differences, 10000 descriptive bootstrap resamples, unresolved-call bounds; all planned analyses reported",
        "baseline_guard": "RNA multiplier 1 and AG2 multiplier 0 must exactly reproduce existing RNA nominations",
        "limitations": "Analytical changes selected after inspecting earlier results. Cohorts and outcomes were already inspected; cross-cohort differences include assay stimulation and candidate selection.",
    }
    save(OUT / "plan.json", plan)
    paths = {"runner": Path(__file__), "plan": OUT / "plan.json", "overlap_helper": neo.ROOT / "src/g2t/research/overlap.py",
             "neo_features": neo.WORK / "candidates.json", "neo_manifest": neo.OUT / "prediction_manifest.json",
             "neo_freeze": neo.OUT / "freeze.json", "bladder_features": bladder.WORK / "complete_features.json",
             "bladder_receipt": bladder.OUT / "feature_receipt.json", "bladder_freeze": bladder.OUT / "freeze.json",
             "neo_helper": Path(neo.__file__), "bladder_helper": Path(bladder.__file__),
             "score_helper": Path(neo.compare.__file__), "weights": neo.ROOT / "handoff/blinded_comparison/weights.json"}
    save(OUT / "freeze.json", {"files": {k: {"path": str(p), "sha256": neo.compare.digest(p)} for k, p in paths.items()},
         "versions": {k: importlib.metadata.version(k) for k in ("numpy", "scipy")}})


def verify():
    snapshot = neo.compare.load(OUT / "freeze.json")
    for label, item in snapshot["files"].items():
        if neo.compare.digest(Path(item["path"])) != item["sha256"]:
            raise ValueError(f"Frozen artifact changed: {label}")
    for name, version in snapshot["versions"].items():
        if importlib.metadata.version(name) != version:
            raise ValueError("Analysis package changed")


def evaluate():
    verify()
    data = cohorts()
    for name, case in data.items():
        case["rows"] = scored_rows(case["rows"])
        previous_key = neo.compare.load(neo.PRIOR / "nomination_key.json") if name == "neostim" else None
        previous_eval = neo.compare.load(bladder.OUT / "evaluation.json") if name == "bladder" else None
        grouped = defaultdict(list)
        for row in case["rows"]:
            grouped[row["patient"]].append(row)
        actual = {r["unit_ref"] for group in grouped.values() for r in top(group, case["study"], "rna", 1)}
        expected = ({r["unit_ref"] for r in previous_key["entries"] if "challenger" in r["rank"]} if previous_key else
                    {r["unit_ref"] for r in previous_eval["nominations"] if r["arm"] == "challenger"})
        if actual != expected:
            raise ValueError("RNA baseline reproduction failed")
    # Lock the cross-study coefficient before evaluating any new target predictions.
    training, exclusions = purge(data["bladder"]["rows"], data["neostim"]["rows"])
    transfer_weight, selection = select(training, data["bladder"]["calls"], data["bladder"]["study"], "rna")
    save(OUT / "transfer_lock.json", {"multiplier": transfer_weight, "selection": selection, "purging": exclusions,
                                      "freeze_sha256": neo.compare.digest(OUT / "freeze.json")})
    results = {}
    nominations = []
    for name, case in data.items():
        rows, calls, study = case["rows"], case["calls"], case["study"]
        patients = sorted({r["patient"] for r in rows})
        for family in ("rna", "ag2"):
            folds = []
            for patient in patients:
                test = [r for r in rows if r["patient"] == patient]
                training, excluded = purge(rows, test)
                parameter, selection = select(training, calls, study, family)
                baseline = {r["unit_ref"] for r in top(test, study, "rna", 1)}
                selected = {r["unit_ref"] for r in top(test, study, family, parameter)}
                folds.append({"patient": patient, "chosen_parameter": parameter, "training_selection": selection,
                              "purging": excluded, "baseline_calls": dict(Counter(calls[u] for u in baseline)),
                              "challenger_calls": dict(Counter(calls[u] for u in selected)),
                              "gain": gain(selected, baseline, calls), "nomination_overlap": len(selected & baseline)})
                nominations.extend({"analysis": f"{name}_{family}_LOPO", "patient": patient, "unit_ref": u} for u in sorted(selected))
            results[f"{name}_{family}_LOPO"] = summarize(folds)
    case = data["neostim"]
    transfer = []
    for patient in sorted({r["patient"] for r in case["rows"]}):
        test = [r for r in case["rows"] if r["patient"] == patient]
        baseline = {r["unit_ref"] for r in top(test, case["study"], "rna", 1)}
        selected = {r["unit_ref"] for r in top(test, case["study"], "rna", transfer_weight)}
        transfer.append({"patient": patient, "chosen_parameter": transfer_weight,
                         "baseline_calls": dict(Counter(case["calls"][u] for u in baseline)),
                         "challenger_calls": dict(Counter(case["calls"][u] for u in selected)),
                         "gain": gain(selected, baseline, case["calls"]), "nomination_overlap": len(selected & baseline)})
        nominations.extend({"analysis": "bladder_to_neostim_RNA_transfer", "patient": patient, "unit_ref": u} for u in sorted(selected))
    results["bladder_to_neostim_RNA_transfer"] = summarize(transfer)
    save(OUT / "evaluation.json", {"analyses": results, "nominations": nominations,
         "freeze_sha256": neo.compare.digest(OUT / "freeze.json"),
         "transfer_lock_sha256": neo.compare.digest(OUT / "transfer_lock.json")})
    for name, result in results.items():
        print(name, result["baseline_calls"], result["challenger_calls"], "extra", result["extra_confirmed_hits"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("freeze", "diagnose", "evaluate"))
    args = parser.parse_args()
    {"freeze": freeze, "diagnose": diagnose, "evaluate": evaluate}[args.step]()
