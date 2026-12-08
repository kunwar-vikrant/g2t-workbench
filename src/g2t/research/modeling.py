"""Patient-grouped research training; JSON weights, never executable pickles."""
from __future__ import annotations

from collections import defaultdict
import hashlib
from pathlib import Path
import random

from ..contracts import ValidationError
from ..evaluation import _metrics
from . import FORMAT_VERSION
from .overlap import audit_overlap, deduplicate, purge_training, rows_with_context
from .registry import FEATURES, Registry, digest, file_digest

SEED = 20261016


def fingerprint():
    paths = sorted(Path(__file__).parent.glob("*.py"))
    # Metrics implementation is part of the locked analytical code as well.
    paths += [Path(__file__).parents[1] / name for name in ("evaluation.py", "benchmark.py")]
    return digest({p.name: file_digest(p) for p in paths})


def _unrevealed(registry, dataset_id):
    document, _ = registry.dataset(dataset_id)
    subjects = {r["subject_id"] for r in document["records"]}
    for row in registry.db.execute("SELECT dataset_id FROM reveals").fetchall():
        inspected, _ = registry.dataset(row[0])
        same_patients = (inspected["subject_namespace"] == document["subject_namespace"] and
                         bool(subjects & {r["subject_id"] for r in inspected["records"]}))
        if inspected["source"]["sha256"] == document["source"]["sha256"] or same_patients:
            raise ValidationError("cohort outcomes have already been inspected; renaming a dataset does not restore holdout status")


def _locked(registry, plan_id):
    registry.verify()
    plan = registry.get_object(plan_id, "plan")
    if plan["code_fingerprint"] != fingerprint():
        raise ValidationError("research code changed after plan locking; do not silently reuse the frozen protocol")
    for key in ("training", "test"):
        doc, _ = registry.dataset(plan[key + "_id"])
        if digest(doc) != plan[key + "_digest"]:
            raise ValidationError("dataset differs from locked plan")
    return plan


def lock_plan(registry: Registry, training_id: str, test_id: str, plan_id: str):
    registry.verify()
    training, train_role = registry.dataset(training_id)
    test, test_role = registry.dataset(test_id)
    if train_role != "development" or test_role != "sealed_test":
        raise ValidationError("plan requires development training and a label-omitted sealed_test")
    _unrevealed(registry, test_id)
    if any(training[k] != test[k] for k in ("unit", "endpoint", "label_definition")):
        raise ValidationError("cannot pool or compare different assay units, endpoints, or label definitions")
    if training["source"]["sha256"] == test["source"]["sha256"]:
        raise ValidationError("training and test must be separate source artifacts")
    for item in registry.list_datasets():
        if item["role"] != "sealed_test" and item["source_sha256"] == test["source"]["sha256"]:
            raise ValidationError("test source is already registered as inspected/labeled")
    # No held-out outcomes participate in feature selection, partitioning, or tuning.
    features = [name for name in FEATURES if any(r["features"][name] is not None for r in training["records"])]
    plan = {"format": FORMAT_VERSION, "training_id": training_id, "test_id": test_id,
            "training_digest": digest(training), "test_digest": digest(test),
            "unit": training["unit"], "endpoint": training["endpoint"],
            "feature_names": features + ["sequence_length", "hydrophobic_fraction"],
            "seed": SEED, "c_grid": [0.1, 1.0, 10.0], "cv_folds": 5,
            "calibration_patient_fraction": 0.2, "top_k": 10, "bootstrap_replicates": 200,
            "primary_metric": "average_precision", "purge": "patient, exact sequence, single substitution/indel, I/L-equivalent; remove training only",
            "preprocessing": "log1p IC50 and TPM, median imputation with all missing indicators, standardization fitted on fit rows only",
            "model": "unweighted L2 logistic regression; C chosen by grouped CV AP; separate-patient Platt calibration",
            "tie_policy": "AP grouped ties; top-k deterministic record ID tie-break, not biological evidence",
            "bootstrap": "paired patient-cluster percentile intervals; exploratory, no multiplicity correction",
            "overlap_audit": audit_overlap(training, test), "code_fingerprint": fingerprint(),
            "interpretation": "same-study retrospective held-out ranking, not independent external validation, vaccine efficacy, or clinical probability"}
    plan["test_features_used_for_purge"] = "Label-blind transductive overlap exclusion only; not a pristine untouched external cohort. All held-out mutation units retained."
    plan["mutation_unit"] = "Source variant/transcript context distinguishes identical windows from different mutations; top-k counts assay mutation units, not distinct vaccine peptides."
    registry.put_object(plan_id, "plan", plan)
    return plan


def feature_matrix(rows, names):
    import numpy as np
    matrix = []
    for row in rows:
        values = []
        for name in names:
            if name == "sequence_length":
                value = len(row["peptide"])
            elif name == "hydrophobic_fraction":
                value = sum(aa in "ACFILMVWY" for aa in row["peptide"]) / len(row["peptide"])
            else:
                value = row["features"][name]
                if value is not None and name in {"binding_ic50_nm", "expression_tpm"}:
                    value = float(np.log1p(value))
            values.append(float("nan") if value is None else value)
        matrix.append(values)
    return np.asarray(matrix, dtype=float)


def fit_preprocessor(x):
    import numpy as np
    medians = [float(np.median(col[~np.isnan(col)])) if (~np.isnan(col)).any() else 0.0 for col in x.T]
    filled = np.concatenate([np.where(np.isnan(x), medians, x), np.isnan(x).astype(float)], axis=1)
    scale = filled.std(axis=0)
    scale[scale == 0] = 1
    return {"medians": medians, "mean": filled.mean(axis=0).tolist(), "scale": scale.tolist()}


def transform(x, preprocessing):
    import numpy as np
    filled = np.concatenate([np.where(np.isnan(x), preprocessing["medians"], x), np.isnan(x).astype(float)], axis=1)
    return (filled - preprocessing["mean"]) / preprocessing["scale"]


def _fit(rows, names, c):
    from sklearn.linear_model import LogisticRegression
    if len({r["label"] for r in rows}) != 2:
        raise ValidationError("each fitting partition must contain both outcome classes")
    x = feature_matrix(rows, names)
    pre = fit_preprocessor(x)
    estimator = LogisticRegression(C=c, max_iter=3000, solver="lbfgs", random_state=SEED)
    estimator.fit(transform(x, pre), [r["label"] for r in rows])
    if estimator.n_iter_[0] >= 3000:
        raise ValidationError("logistic model failed to converge")
    return {"preprocessing": pre, "coefficients": estimator.coef_[0].tolist(),
            "intercept": float(estimator.intercept_[0])}


def decision(rows, names, weights):
    import numpy as np
    return transform(feature_matrix(rows, names), weights["preprocessing"]) @ np.asarray(weights["coefficients"]) + weights["intercept"]


def probabilities(rows, model):
    from scipy.special import expit
    z = decision(rows, model["feature_names"], model["weights"])
    return expit(model["calibration"]["slope"] * z + model["calibration"]["intercept"]).tolist()


def train_model(registry: Registry, plan_id: str, model_id: str):
    import numpy as np
    import sklearn
    import scipy
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import average_precision_score
    from sklearn.model_selection import StratifiedGroupKFold
    plan = _locked(registry, plan_id)
    _unrevealed(registry, plan["test_id"])
    training, _ = registry.dataset(plan["training_id"])
    test, _ = registry.dataset(plan["test_id"])
    original, duplicates = deduplicate(rows_with_context(training))
    training_rows, test_purge = purge_training(original, rows_with_context(test))
    subjects = sorted({r["subject_key"] for r in training_rows},
                      key=lambda s: hashlib.sha256(f"{plan['seed']}:{s}".encode()).hexdigest())
    if len(subjects) < 10:
        raise ValidationError("at least 10 retained development patients required")
    calibration_subjects = set(subjects[:max(2, round(len(subjects) * plan["calibration_patient_fraction"]))])
    calibration = [r for r in training_rows if r["subject_key"] in calibration_subjects]
    fitting = [r for r in training_rows if r["subject_key"] not in calibration_subjects]
    fitting, calibration_purge = purge_training(fitting, calibration)
    if len({r["label"] for r in calibration}) != 2:
        raise ValidationError("separate calibration patients must contain both classes")
    names = plan["feature_names"]
    folds = StratifiedGroupKFold(n_splits=plan["cv_folds"], shuffle=True, random_state=plan["seed"])
    partitions = []
    for train_indices, valid_indices in folds.split(np.zeros(len(fitting)), [r["label"] for r in fitting], [r["subject_key"] for r in fitting]):
        valid = [fitting[i] for i in valid_indices]
        fit, purge = purge_training([fitting[i] for i in train_indices], valid)
        if len({r["label"] for r in valid}) != 2:
            raise ValidationError("each CV validation fold must contain both classes")
        partitions.append((fit, valid, purge))
    cv_results = []
    for c in plan["c_grid"]:
        aps = [float(average_precision_score([r["label"] for r in valid], decision(valid, names, _fit(fit, names, c))))
               for fit, valid, _ in partitions]
        cv_results.append({"c": c, "fold_average_precision": aps, "mean_average_precision": float(np.mean(aps))})
    selected = max(cv_results, key=lambda result: (result["mean_average_precision"], -result["c"]))["c"]
    weights = _fit(fitting, names, selected)
    z = decision(calibration, names, weights).reshape(-1, 1)
    calibrator = LogisticRegression(C=1.0, solver="lbfgs", max_iter=3000, random_state=plan["seed"])
    calibrator.fit(z, [r["label"] for r in calibration])
    slope = float(calibrator.coef_[0, 0])
    if slope <= 0:
        raise ValidationError("calibration reverses ranking; stop and investigate using development data only")
    model = {"format": FORMAT_VERSION, "plan_id": plan_id, "plan_digest": digest(plan),
             "feature_names": names, "weights": weights, "selected_c": selected,
             "calibration": {"slope": slope, "intercept": float(calibrator.intercept_[0]),
                             "scope": "source-specific assay probability estimate, not treatment success or transferable prevalence"},
             "cv_development_only": cv_results, "cv_fold_purges": [p for _, _, p in partitions],
             "duplicate_records_removed": duplicates, "test_feature_purge": test_purge,
             "calibration_purge": calibration_purge,
             "fit_patients": sorted({r["subject_key"] for r in fitting}),
             "calibration_patients": sorted(calibration_subjects),
             "fit_records": len(fitting), "fit_positives": sum(r["label"] for r in fitting),
             "calibration_records": len(calibration), "calibration_positives": sum(r["label"] for r in calibration),
             "fit_record_digest": digest([r["record_id"] for r in fitting]),
             "versions": {"numpy": np.__version__, "sklearn": sklearn.__version__, "scipy": scipy.__version__},
             "code_fingerprint": plan["code_fingerprint"], "clinical_use": "prohibited; no eligibility or medicine design connection"}
    registry.put_object(model_id, "model", model)
    return model


def freeze_test(registry: Registry, model_id: str, run_id: str):
    model = registry.get_object(model_id, "model")
    plan = _locked(registry, model["plan_id"])
    _unrevealed(registry, plan["test_id"])
    if model["plan_digest"] != digest(plan):
        raise ValidationError("model-plan mismatch")
    test, _ = registry.dataset(plan["test_id"])
    rows, duplicates = deduplicate(rows_with_context(test))
    scores = probabilities(rows, model)
    predictions = [{"record_id": r["record_id"], "subject_id": r["subject_id"], "peptide": r["peptide"],
                    "hla_allele": r["hla_allele"], "probability": s, "features": r["features"]}
                   for r, s in zip(rows, scores)]
    frozen = {"plan_id": model["plan_id"], "plan_digest": digest(plan), "model_id": model_id,
              "model_digest": digest(model), "test_id": plan["test_id"], "test_digest": digest(test),
              "predictions": predictions, "duplicate_records_removed": duplicates,
              "source_sha256": test["source"]["sha256"], "code_fingerprint": fingerprint()}
    registry.put_object(run_id, "predictions", frozen)
    return frozen


def _calibration(rows):
    brier = sum((r["score"] - r["label"]) ** 2 for r in rows) / len(rows)
    bins = []
    for i in range(10):
        group = [r for r in rows if min(int(r["score"] * 10), 9) == i]
        if group:
            bins.append({"lower": i / 10, "upper": (i+1) / 10, "count": len(group),
                         "mean_prediction": sum(r["score"] for r in group) / len(group),
                         "observed_fraction": sum(r["label"] for r in group) / len(group)})
    return {"brier_score": brier, "ece_10_equal_width_bins": sum(b["count"] * abs(b["mean_prediction"] - b["observed_fraction"]) for b in bins) / len(rows), "bins": bins}


def evaluate_test(registry: Registry, run_id: str, outcomes: list[dict], source: Path):
    import numpy as np
    frozen = registry.get_object(run_id, "predictions")
    plan = _locked(registry, frozen["plan_id"])
    _unrevealed(registry, plan["test_id"])
    if frozen["model_digest"] != digest(registry.get_object(frozen["model_id"], "model")):
        raise ValidationError("frozen model differs from registered model")
    if frozen["plan_digest"] != digest(plan) or frozen["code_fingerprint"] != fingerprint():
        raise ValidationError("frozen predictions differ from locked protocol")
    test, _ = registry.dataset(plan["test_id"])
    if file_digest(source) != frozen["source_sha256"] or frozen["test_digest"] != digest(test):
        raise ValidationError("test source or feature dataset mismatch")
    if not isinstance(outcomes, list) or len(outcomes) != len(test["records"]):
        raise ValidationError("complete original test outcomes are required")
    by_id = {}
    for row in outcomes:
        if not isinstance(row, dict) or set(row) != {"record_id", "subject_id", "peptide", "label"} or type(row["label"]) is not bool:
            raise ValidationError("outcome must contain exact IDs, sequence, and boolean label")
        if row["record_id"] in by_id:
            raise ValidationError("duplicate outcome ID")
        by_id[row["record_id"]] = row
    if set(by_id) != {r["record_id"] for r in test["records"]}:
        raise ValidationError("outcome IDs do not match all source records")
    units = {}
    for row in test["records"]:
        outcome = by_id[row["record_id"]]
        if any(outcome[k] != row[k] for k in ("subject_id", "peptide")):
            raise ValidationError("outcome identity/sequence mismatch")
        key = (row["subject_id"], row["peptide"], row["hla_allele"], row["assay_context"])
        if key in units and units[key] != outcome["label"]:
            raise ValidationError("conflicting outcomes on duplicate assay unit")
        units[key] = outcome["label"]
    rows = [{"case_id": r["subject_id"], "candidate_id": r["record_id"], "score": r["probability"],
             "label": by_id[r["record_id"]]["label"]} for r in frozen["predictions"]]
    # Commit the reveal before computing or returning metrics; failed analyses
    # after this point cannot be rebranded as a fresh held-out evaluation.
    registry.reveal_once(plan["test_id"], run_id, outcomes)
    result = {"format": FORMAT_VERSION, "run_id": run_id, "unit": plan["unit"], "endpoint": plan["endpoint"],
              "metrics": _metrics(rows, plan["top_k"]), "calibration": _calibration(rows), "baselines": {},
              "freeze_digest": digest(frozen), "outcomes_digest": digest(outcomes), "protocol_digest": digest(plan),
              "clinical_readiness": "not established", "external_validation": False,
              "limitations": ["Public retrospective same-study test; local chronological controls are not independent blinding.",
                              "Source training negatives were expression-balanced; assay probability calibration may not transfer to unselected populations.",
                              "Only source-annotated experimental recognition; no treatment, vaccine efficacy, safety, or survival labels.",
                              "Patient IDs may miss unreported aliases; whole-window similarity can miss shared embedded minimal epitopes.",
                              "Missing HLA/presentation information is not synthesized. No review eligibility is granted.",
                              "Primary metric and fixed model selected without local held-out outcomes; multiple baselines and intervals are exploratory."]}
    mappings = {"expression": ("expression_tpm" if "expression_tpm" in plan["feature_names"] else "expression_decile", 1),
                "binding": ("binding_ic50_nm", -1), "presentation": ("presentation_percentile", -1)}
    baseline_rows = {}
    for name, (feature, sign) in mappings.items():
        selected = [(r, p["features"][feature]) for r, p in zip(rows, frozen["predictions"]) if p["features"][feature] is not None]
        if not selected:
            result["baselines"][name] = {"available": False, "reason": "not supplied in this source"}
            continue
        base = [{**r, "score": sign * value} for r, value in selected]
        paired = [r for r, _ in selected]
        baseline_rows[name] = (paired, base)
        result["baselines"][name] = {"available": True, "raw_feature": feature, "coverage": len(base) / len(rows),
                                     "metrics": _metrics(base, plan["top_k"]), "model_on_same_records": _metrics(paired, plan["top_k"])}
    rng = random.Random(plan["seed"])
    subjects = sorted({r["case_id"] for r in rows})
    groups = defaultdict(list)
    for r in rows:
        groups[r["case_id"]].append(r)
    samples = defaultdict(list)
    paired_samples = defaultdict(list)
    metrics = ("auroc", "average_precision", "macro_precision_at_k", "macro_recall_at_k")
    for _ in range(plan["bootstrap_replicates"]):
        draw = rng.choices(subjects, k=len(subjects))
        sampled = [{**r, "case_id": str(i)} for i, s in enumerate(draw) for r in groups[s]]
        measured = _metrics(sampled, plan["top_k"])
        for key in metrics:
            if measured[key] is not None:
                samples[key].append(measured[key])
        for name, (paired, base) in baseline_rows.items():
            measured_pair = []
            for cohort in (paired, base):
                indexed = defaultdict(list)
                for r in cohort:
                    indexed[r["case_id"]].append(r)
                sample = [{**r, "case_id": str(i)} for i, s in enumerate(draw) for r in indexed[s]]
                measured_pair.append(_metrics(sample, plan["top_k"]) if sample else None)
            for key in metrics:
                if all(m is not None and m[key] is not None for m in measured_pair):
                    paired_samples[name + ":" + key].append(measured_pair[0][key] - measured_pair[1][key])
    interval = lambda values: {"lower": float(np.percentile(values, 2.5)), "upper": float(np.percentile(values, 97.5)), "valid_replicates": len(values)} if values else None
    result["patient_cluster_bootstrap_95_intervals"] = {k: interval(v) for k, v in samples.items()}
    result["paired_model_minus_baseline_95_intervals"] = {k: interval(v) for k, v in paired_samples.items()}
    result["bootstrap_replicates"] = plan["bootstrap_replicates"]
    registry.put_object(run_id + "-evaluation", "evaluation", result)
    return result
