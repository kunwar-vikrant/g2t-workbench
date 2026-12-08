"""Prespecified nested patient validation of the mutation-effect addition."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit

import alphagenome2_improve_pilot as pilot
from alphagenome2_pilot import save


STRENGTHS = (.1, 1, 10, 100, 1000, 10000)


def declare():
    save(pilot.OUT / "nested_plan.json", {
        "scope": "Additional prespecified robustness analysis; original primary analysis retained",
        "selection": "Nested leave-one-patient-out; choose C by mean inner-held-out patient logistic loss",
        "C_grid": list(STRENGTHS),
        "model": "Frozen v04 challenger logit offset plus unpenalized intercept and nonnegative mutation-RNA-effect coefficient; L2 penalty on coefficient only",
        "loss": "Mean patient-weighted logistic loss plus coefficient squared divided by 2C",
        "preprocessing": "Fit feature mean/SD only on fitting patients; purge held-out I/L-equivalent peptides and identical DNA variants at both outer and inner levels",
        "ties": "Smaller C when inner losses tie; original nomination tie rule",
        "endpoint": "Same source calls and same eligible candidate pool as the frozen primary analysis",
        "runner_sha256": pilot.compare.digest(Path(__file__)),
        "primary_freeze_sha256": pilot.compare.digest(pilot.OUT / "freeze.json"),
        "declared_before_source_outcome_join": not (pilot.OUT / "outcome_access.json").exists(),
    })


def purge(records, heldout, labels):
    patients = {r["patient"] for r in heldout}
    peptides = {r["peptide"].replace("I", "L") for r in heldout}
    variants = {pilot.variant_key(r) for r in heldout}
    return [r for r in records if r["patient"] not in patients
            and r["peptide"].replace("I", "L") not in peptides
            and pilot.variant_key(r) not in variants
            and labels[r["unit_ref"]] in pilot.compare.INTERPRETABLE]


def fit(rows, labels, strength):
    raw = np.array([r["mutation_rna_effect"] for r in rows])
    mean, scale = float(raw.mean()), float(raw.std()) or 1.0
    feature = (raw - mean) / scale
    offset = logit([r["scores"]["challenger"] for r in rows])
    y = np.array([labels[r["unit_ref"]] == "positive" for r in rows], dtype=float)
    sizes = Counter(r["patient"] for r in rows)
    weights = np.array([1 / sizes[r["patient"]] for r in rows])
    weights /= weights.sum()

    def objective(beta):
        eta = offset + beta[0] + beta[1] * feature
        residual = expit(eta) - y
        loss = float(np.dot(weights, np.logaddexp(0, eta) - y * eta) + beta[1] ** 2 / (2 * strength))
        gradient = np.array([np.dot(weights, residual),
                             np.dot(weights, residual * feature) + beta[1] / strength])
        return loss, gradient

    result = minimize(objective, np.zeros(2), jac=True, bounds=[(None, None), (0, None)],
                      method="L-BFGS-B", options={"maxiter": 500, "ftol": 1e-12, "gtol": 1e-8})
    if not result.success:
        raise ValueError(f"Nested optimizer failed: {result.message}")
    return {"coef": result.x.tolist(), "mean": mean, "scale": scale}


def linear_scores(rows, model):
    intercept, coefficient = model["coef"]
    return (logit([r["scores"]["challenger"] for r in rows]) + intercept
            + coefficient * (np.array([r["mutation_rna_effect"] for r in rows]) - model["mean"]) / model["scale"])


def evaluate():
    pilot.verify()
    plan = pilot.compare.load(pilot.OUT / "nested_plan.json")
    if (plan["runner_sha256"] != pilot.compare.digest(Path(__file__))
            or plan["primary_freeze_sha256"] != pilot.compare.digest(pilot.OUT / "freeze.json")):
        raise ValueError("Nested declaration changed")
    receipt = pilot.compare.load(pilot.OUT / "feature_receipt.json")
    if receipt["features_sha256"] != pilot.compare.digest(pilot.WORK / "complete_features.json"):
        raise ValueError("Feature table changed")
    records = pilot.compare.load(pilot.WORK / "complete_features.json")
    labels = pilot.calls(records)
    weights = pilot.compare.models()
    for row in records:
        row["scores"] = pilot.compare.rank_scores(weights, row["el_percentile"], row["measured_rna_tpm"])
    patients = sorted({r["patient"] for r in records})
    folds, nominations = [], []
    for patient in patients:
        test = [r for r in records if r["patient"] == patient]
        train = purge(records, test, labels)
        inner_losses = {strength: [] for strength in STRENGTHS}
        for inner_patient in sorted({r["patient"] for r in train}):
            validation = [r for r in train if r["patient"] == inner_patient]
            fitting = purge(train, validation, labels)
            truth = np.array([labels[r["unit_ref"]] == "positive" for r in validation], dtype=float)
            for strength in STRENGTHS:
                model = fit(fitting, labels, strength)
                eta = linear_scores(validation, model)
                inner_losses[strength].append(float(np.mean(np.logaddexp(0, eta) - truth * eta)))
        averaged = {strength: float(np.mean(values)) for strength, values in inner_losses.items()}
        chosen = min(STRENGTHS, key=lambda strength: (averaged[strength], strength))
        model = fit(train, labels, chosen)
        for row, score in zip(test, linear_scores(test, model)):
            row["scores"]["mutation_nested"] = float(score)
        counts = {}
        selections = {}
        for arm in ("binding_only", "challenger", "mutation_nested"):
            selections[arm] = {r["unit_ref"] for r in pilot.top_ten(test, arm)}
            counts[arm] = dict(Counter(labels[u] for u in selections[arm]))
            nominations.extend({"patient": patient, "arm": arm, "unit_ref": u} for u in sorted(selections[arm]))
        bounds = {}
        for comparator in pilot.ARMS[:2]:
            new_only = selections["mutation_nested"] - selections[comparator]
            old_only = selections[comparator] - selections["mutation_nested"]
            gain = sum(labels[u] == "positive" for u in new_only) - sum(labels[u] == "positive" for u in old_only)
            bounds[comparator] = [gain - sum(labels[u] not in pilot.compare.INTERPRETABLE for u in old_only),
                                  gain + sum(labels[u] not in pilot.compare.INTERPRETABLE for u in new_only)]
        folds.append({"patient": patient, "selected_C": chosen, "inner_loss": averaged,
                      "fit": model, "training_rows": len(train), "arm_status_counts": counts, "gain_bounds": bounds})
        print(f"Nested patient completed {len(folds)}/{len(patients)}", flush=True)
    totals = {arm: dict(sum((Counter(f["arm_status_counts"][arm]) for f in folds), Counter()))
              for arm in ("binding_only", "challenger", "mutation_nested")}
    comparisons = {}
    for comparator in pilot.ARMS[:2]:
        differences = [f["arm_status_counts"]["mutation_nested"].get("positive", 0)
                       - f["arm_status_counts"][comparator].get("positive", 0) for f in folds]
        samples = np.random.default_rng(20261125).choice(differences, size=(10000, len(patients)), replace=True).mean(axis=1)
        comparisons[comparator] = {"extra_confirmed_hits": sum(differences),
            "paired_patient_bootstrap_95": np.quantile(samples, [.025, .975]).tolist(),
            "patient_better_tied_worse": [sum(d > 0 for d in differences), sum(d == 0 for d in differences), sum(d < 0 for d in differences)],
            "total_gain_bounds": [sum(f["gain_bounds"][comparator][i] for f in folds) for i in range(2)]}
    save(pilot.OUT / "nested_evaluation.json", {"patients": len(patients), "candidates": len(records),
        "arm_status_counts": totals, "comparisons": comparisons, "per_patient": folds, "nominations": nominations,
        "plan_sha256": pilot.compare.digest(pilot.OUT / "nested_plan.json"),
        "feature_receipt_sha256": pilot.compare.digest(pilot.OUT / "feature_receipt.json")})
    print(totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("declare", "evaluate"))
    args = parser.parse_args()
    {"declare": declare, "evaluate": evaluate}[args.step]()
