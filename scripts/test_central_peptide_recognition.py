"""Test a small recognition-oriented pairwise ranker against the frozen RNA model."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import investigate_ag2_and_reweight_rna as audit
from alphagenome2_pilot import save


OUT = audit.neo.ROOT / "outputs/central_peptide_ranker_20261125"
STRENGTHS = (0.0, .1, 1.0, 10.0)
KD = dict(zip("ACDEFGHIKLMNPQRSTVWY", (1.8, 2.5, -3.5, -3.5, 2.8, -.4, -3.2, 4.5, -3.9, 3.8,
                                          1.9, -3.5, -1.6, -3.5, -4.5, -.8, -.7, 4.2, -.9, -1.3)))


def peptide_features(peptide):
    central = peptide[3:-1]
    if not central or any(aa not in KD for aa in central):
        raise ValueError("Invalid central peptide segment")
    return [sum(KD[aa] for aa in central) / len(central),
            sum(aa in "FYW" for aa in central) / len(central)]


def fit(rows, calls, strength):
    raw = np.array([peptide_features(r["peptide"]) for r in rows])
    mean, scale = raw.mean(axis=0), raw.std(axis=0)
    scale[scale == 0] = 1
    model = {"coef": [0.0, 0.0], "mean": mean.tolist(), "scale": scale.tolist(), "C": strength}
    if strength == 0:
        return model
    groups = defaultdict(list)
    for row, feature in zip(rows, (raw - mean) / scale):
        groups[row["patient"]].append((row, feature))
    differences, offsets, pair_weights = [], [], []
    for group in groups.values():
        positives = [(r, f) for r, f in group if calls[r["unit_ref"]] == "positive"]
        negatives = [(r, f) for r, f in group if calls[r["unit_ref"]] == "negative"]
        if not positives or not negatives:
            continue
        feature_delta = np.array([f for _, f in positives])[:, None, :] - np.array([f for _, f in negatives])[None, :, :]
        offset_delta = np.array([r["base_logit"] for r, _ in positives])[:, None] - np.array([r["base_logit"] for r, _ in negatives])[None, :]
        differences.append(feature_delta.reshape(-1, 2))
        offsets.append(offset_delta.ravel())
        pair_weights.append(np.full(offset_delta.size, 1 / offset_delta.size))
    if not differences:
        return model
    design = np.concatenate(differences)
    offset = np.concatenate(offsets)
    weights = np.concatenate(pair_weights) / len(pair_weights)

    def objective(beta):
        margin = offset + design @ beta
        loss = float(np.dot(weights, np.logaddexp(0, -margin)) + np.dot(beta, beta) / (2 * strength))
        gradient = -(design.T @ (weights * expit(-margin))) + beta / strength
        return loss, gradient

    result = minimize(objective, np.zeros(2), jac=True, method="L-BFGS-B",
                      options={"maxiter": 500, "ftol": 1e-12, "gtol": 1e-8})
    if not result.success:
        raise ValueError(f"Pairwise optimizer failed: {result.message}")
    model["coef"] = result.x.tolist()
    return model


def scores(rows, model):
    raw = np.array([peptide_features(r["peptide"]) for r in rows])
    return np.array([r["base_logit"] for r in rows]) + ((raw - model["mean"]) / model["scale"]) @ model["coef"]


def top(rows, model, study):
    ranked = []
    for row, value in zip(rows, scores(rows, model)):
        tie = audit.neo.compare.sha(audit.neo.compare.canonical(
            ["g2t-blinded-v1", study, row["patient"], row["unit_ref"]]))
        ranked.append((-float(value), tie, row["unit_ref"]))
    return {ref for _, _, ref in sorted(ranked)[:10]}


def choose(rows, calls, study):
    patients = sorted({r["patient"] for r in rows})
    grouped = [[p for i, p in enumerate(patients) if i % 3 == fold] for fold in range(3)]
    validation_hits = {strength: [] for strength in STRENGTHS}
    for validation_patients in grouped:
        validation = [r for r in rows if r["patient"] in validation_patients]
        training, _ = audit.purge(rows, validation)
        if not training or not validation:
            continue
        for strength in STRENGTHS:
            model = fit(training, calls, strength)
            for patient in validation_patients:
                panel = [r for r in validation if r["patient"] == patient]
                if len(panel) >= 10:
                    validation_hits[strength].append(sum(calls[u] == "positive" for u in top(panel, model, study)))
    objectives = [float(np.mean(validation_hits[c])) if validation_hits[c] else 0.0 for c in STRENGTHS]
    index = max(range(len(STRENGTHS)), key=lambda i: (objectives[i], -i))
    return fit(rows, calls, STRENGTHS[index]), {"C_grid": list(STRENGTHS), "inner_mean_hits10": objectives,
                                               "selected_C": STRENGTHS[index]}


def declare():
    OUT.mkdir(exist_ok=True)
    plan = {
        "scope": "Additional exploratory hypothesis after diagnosis and failed reweighting controls; all outcomes previously inspected",
        "mechanism": "Central peptide residue chemistry as an approximate T-cell-facing sequence proxy",
        "features": "Mean Kyte-Doolittle hydropathy and fraction F/Y/W in peptide positions 4 through penultimate",
        "structure_limitation": "A fixed positional proxy does not establish actual allele-specific TCR contacts",
        "source_rationale": "https://doi.org/10.3389/fimmu.2024.1360281",
        "model": "Frozen EL/RNA logit offset plus two signed fitted features; within-patient positive-negative pairwise logistic ranking loss, equal weight per informative patient, L2 on added coefficients",
        "C_grid": list(STRENGTHS), "baseline_option": "C=0 gives the original RNA model",
        "selection": "Three deterministic patient-group inner folds, maximize mean confirmed hits at ten, prefer smaller C on ties",
        "primary_test": "Bladder to NEO-STIM transport. Purge NEO-STIM one-edit/I-L sequence families from bladder fitting before all selection; lock fitted model before target evaluation",
        "secondary_test": "Outer leave-one-bladder-patient-out nested validation",
        "purging": "Same patient, same DNA variant, exact and one-edit peptides after I/L canonicalization at both outer and inner boundaries",
        "cohorts": "Same 4850 bladder and 177 NEO-STIM candidates; source calls and tie rules unchanged",
        "reporting": "Report both tests, all baseline-option selections, descriptive patient bootstrap and unresolved-call bounds; no automatic promotion",
    }
    save(OUT / "plan.json", plan)
    paths = {"runner": Path(__file__), "audit_runner": Path(audit.__file__), "plan": OUT / "plan.json",
             "audit_freeze": audit.OUT / "freeze.json", "bladder_features": audit.bladder.WORK / "complete_features.json",
             "neo_features": audit.neo.WORK / "candidates.json", "weights": audit.neo.ROOT / "handoff/blinded_comparison/weights.json"}
    save(OUT / "freeze.json", {"files": {k: {"path": str(p), "sha256": audit.neo.compare.digest(p)} for k, p in paths.items()}})


def verify():
    for label, entry in audit.neo.compare.load(OUT / "freeze.json")["files"].items():
        if audit.neo.compare.digest(Path(entry["path"])) != entry["sha256"]:
            raise ValueError(f"Frozen recognition artifact changed: {label}")
    audit.verify()


def score_panel(panel, calls, model, study):
    selected = top(panel, model, study)
    baseline = {r["unit_ref"] for r in audit.top(panel, study, "rna", 1)}
    return {"patient": panel[0]["patient"], "baseline_calls": dict(Counter(calls[u] for u in baseline)),
            "challenger_calls": dict(Counter(calls[u] for u in selected)),
            "gain": audit.gain(selected, baseline, calls), "model": model,
            "nomination_overlap": len(selected & baseline)}, selected


def evaluate():
    verify()
    data = audit.cohorts()
    for case in data.values():
        case["rows"] = audit.scored_rows(case["rows"])
    source, target = data["bladder"], data["neostim"]
    training, purging = audit.purge(source["rows"], target["rows"])
    transfer_model, selection = choose(training, source["calls"], source["study"])
    save(OUT / "transfer_lock.json", {"model": transfer_model, "selection": selection, "purging": purging,
                                      "freeze_sha256": audit.neo.compare.digest(OUT / "freeze.json")})
    results, nominations = {}, []
    transfer = []
    for patient in sorted({r["patient"] for r in target["rows"]}):
        panel = [r for r in target["rows"] if r["patient"] == patient]
        detail, selected = score_panel(panel, target["calls"], transfer_model, target["study"])
        transfer.append(detail)
        nominations.extend({"analysis": "bladder_to_neostim", "patient": patient, "unit_ref": u} for u in sorted(selected))
    results["bladder_to_neostim"] = audit.summarize(transfer)
    folds = []
    for patient in sorted({r["patient"] for r in source["rows"]}):
        panel = [r for r in source["rows"] if r["patient"] == patient]
        training, purging = audit.purge(source["rows"], panel)
        model, selection = choose(training, source["calls"], source["study"])
        detail, selected = score_panel(panel, source["calls"], model, source["study"])
        detail["inner_selection"] = selection
        detail["purging"] = purging
        folds.append(detail)
        nominations.extend({"analysis": "bladder_nested_LOPO", "patient": patient, "unit_ref": u} for u in sorted(selected))
        print(f"Recognition fold {len(folds)}/24", flush=True)
    results["bladder_nested_LOPO"] = audit.summarize(folds)
    save(OUT / "evaluation.json", {"analyses": results, "nominations": nominations,
         "freeze_sha256": audit.neo.compare.digest(OUT / "freeze.json"),
         "transfer_lock_sha256": audit.neo.compare.digest(OUT / "transfer_lock.json")})
    for name, result in results.items():
        print(name, result["baseline_calls"], result["challenger_calls"], "extra", result["extra_confirmed_hits"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("declare", "evaluate"))
    args = parser.parse_args()
    {"declare": declare, "evaluate": evaluate}[args.step]()
