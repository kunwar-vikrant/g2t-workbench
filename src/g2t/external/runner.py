from __future__ import annotations

from datetime import UTC, datetime
import math
from pathlib import Path
import shutil

from ..contracts import ValidationError, load_json, object_value, text_value
from ..research import modeling
from ..research.overlap import audit_overlap, deduplicate, rows_with_context
from ..research.registry import FEATURES, Registry, digest, file_digest, _identifier
from . import FORMAT


def fingerprint():
    return digest({"external": {p.name: file_digest(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
                   "research": modeling.fingerprint(),
                   "contracts": file_digest(Path(__file__).parents[1] / "contracts.py")})


def load_model(registry: Registry, model_id: str):
    model = registry.get_object(model_id, "model")
    original = modeling._locked(registry, model["plan_id"])
    if model["plan_digest"] != digest(original) or model["code_fingerprint"] != original["code_fingerprint"]:
        raise ValidationError("saved model no longer matches its original locked protocol")
    names = model["feature_names"]
    allowed = set(FEATURES) | {"sequence_length", "hydrophobic_fraction"}
    if not names or names != original["feature_names"] or len(names) != len(set(names)) or set(names) - allowed:
        raise ValidationError("unsupported saved-model feature layout")
    width = len(names)
    weights = model["weights"]
    pre = weights["preprocessing"]
    for values, count in ((pre["medians"], width), (pre["mean"], width*2),
                          (pre["scale"], width*2), (weights["coefficients"], width*2)):
        if not isinstance(values, list) or len(values) != count:
            raise ValidationError("invalid saved-model coefficient dimensions")
        if any(type(v) not in (int, float) or abs(v) > 1e100 or not math.isfinite(v) for v in values):
            raise ValidationError("nonfinite saved-model coefficient")
    for value in (weights["intercept"], model["calibration"]["slope"], model["calibration"]["intercept"]):
        if type(value) not in (int, float) or abs(value) > 1e100 or not math.isfinite(value):
            raise ValidationError("invalid model intercept or calibration")
    if any(v <= 0 for v in pre["scale"]) or model["calibration"]["slope"] <= 0:
        raise ValidationError("invalid model scale or reversed calibration")
    return model, original


def validate_protocol(document, names):
    document = object_value(document, "external protocol")
    keys = {"purpose", "feature_equivalence", "assay_equivalence", "identity_review", "aliases", "top_k",
            "missing_outcomes", "max_missing_fraction", "bootstrap_replicates", "seed"}
    if set(document) != keys:
        raise ValidationError("external protocol fields must be: " + ", ".join(sorted(keys)))
    if document["purpose"] not in {"external_research", "software_rehearsal"}:
        raise ValidationError("purpose must be external_research or software_rehearsal")
    if document["missing_outcomes"] not in {"forbid", "screened_only"}:
        raise ValidationError("specify missing_outcomes=forbid or screened_only before freezing")
    for name, lower, upper in (("top_k", 1, 100), ("bootstrap_replicates", 20, 2000), ("seed", 0, 2**32-1)):
        if type(document[name]) is not int or not lower <= document[name] <= upper:
            raise ValidationError(f"{name} must be an integer in [{lower},{upper}]")
    fraction = document["max_missing_fraction"]
    if type(fraction) not in (int, float) or not 0 <= fraction < 1:
        raise ValidationError("max_missing_fraction must be numeric in [0,1)")
    for name in ("assay_equivalence", "identity_review"):
        text_value(document[name], name)
    methods = object_value(document["feature_equivalence"], "feature equivalence")
    if set(methods) != set(names) & set(FEATURES):
        raise ValidationError("each raw model feature requires a curator's units/methods equivalence explanation")
    for name, reason in methods.items():
        text_value(reason, name)
    aliases = object_value(document["aliases"], "aliases")
    for key, value in aliases.items():
        text_value(key, "alias key")
        text_value(value, "canonical subject identity")
        if ":" not in key or (value in aliases and value != key):
            raise ValidationError("aliases require namespace:subject keys and one-step canonical values, not chains/cycles")
    return document


def references(registry, original):
    ids = {original["training_id"], original["test_id"]}
    ids.update(r[0] for r in registry.db.execute("SELECT dataset_id FROM datasets WHERE role!='sealed_test'"))
    ids.update(r[0] for r in registry.db.execute("SELECT dataset_id FROM reveals"))
    return {name: registry.dataset(name)[0] for name in sorted(ids)}


def audit(registry: Registry, model_id: str, test_id: str, protocol: dict):
    registry.verify()
    model, original = load_model(registry, model_id)
    protocol = validate_protocol(protocol, model["feature_names"])
    target, role = registry.dataset(test_id)
    training, _ = registry.dataset(original["training_id"])
    if role != "sealed_test":
        raise ValidationError("external target must be label-omitted sealed_test, not an inspected cohort")
    modeling._unrevealed(registry, test_id)
    if any(target[key] != training[key] for key in ("unit", "endpoint")):
        raise ValidationError("external assay unit/endpoint differs from model development")
    unique, duplicates = deduplicate(rows_with_context(target))
    if duplicates:
        raise ValidationError("duplicate assay units must be resolved before locking; external runner never silently drops rows")
    refs = references(registry, original)
    blockers, overlaps = [], []
    for identifier, reference in refs.items():
        overlap = audit_overlap(reference, target, aliases=protocol["aliases"])
        overlaps.append(overlap)
        if overlap["same_source_artifact"] or overlap["same_study"] or any(overlap["counts"].values()):
            blockers.append("known source/study/patient/sequence overlap with " + identifier)
    qc = {}
    for feature in model["feature_names"]:
        if feature not in FEATURES:
            continue
        known = [r["features"][feature] for r in training["records"] if r["features"][feature] is not None]
        values = [r["features"][feature] for r in unique if r["features"][feature] is not None]
        missing = 1 - len(values)/len(unique)
        limits = [min(known), max(known)] if known else None
        qc[feature] = {"missing_count": len(unique)-len(values), "missing_fraction": missing,
                       "development_method": training["feature_methods"][feature], "external_method": target["feature_methods"][feature],
                       "development_range": limits,
                       "external_range": [min(values), max(values)] if values else None,
                       "outside_development_range": sum(v < limits[0] or v > limits[1] for v in values) if limits else None}
        if missing > protocol["max_missing_fraction"]:
            blockers.append("excess missing model feature: " + feature)
    if protocol["purpose"] == "external_research" and any(
        token in (target["dataset_id"] + " " + target["source"]["url"]).lower() for token in ("synthetic", "example.invalid")):
        blockers.append("synthetic fixture cannot be declared external biological research")
    return {"format": FORMAT, "model_id": model_id, "model_digest": digest(model), "test_id": test_id,
            "test_digest": digest(target), "reference_digests": {key: digest(value) for key, value in refs.items()},
            "protocol": protocol, "feature_qc": qc, "overlaps": overlaps, "blockers": blockers,
            "ready_to_lock": not blockers, "external_validation_established": False,
            "warnings": ["Curator equivalence statements are declarations, not verified scientific equivalence.",
                         "Source-specific deciles may not transfer across cohorts; prediction probabilities are not clinically calibrated.",
                         "Whole-window checks can miss shared embedded epitopes; unknown patient aliases/predictor training overlap need independent review.",
                         "No known overlap is not proof of independence; local registry administrators remain trusted."]}


def lock(registry, model_id, test_id, protocol_id, protocol):
    _identifier(protocol_id, "protocol_id")
    if len(protocol_id) > 70:
        raise ValidationError("external protocol ID must have at most 70 characters")
    registry.db.execute("BEGIN IMMEDIATE")
    try:
        result = audit(registry, model_id, test_id, protocol)
        if result["blockers"]:
            raise ValidationError("external audit blocked: " + "; ".join(result["blockers"]))
        target, _ = registry.dataset(test_id)
        for row in registry.db.execute("SELECT object_id FROM objects WHERE kind='external_plan'").fetchall():
            old = registry.get_object(row[0], "external_plan")
            if old["source_sha256"] == target["source"]["sha256"]:
                raise ValidationError("one locked external protocol per source artifact; do not select among multiple analyses")
        result.update(code_fingerprint=fingerprint(), source_sha256=target["source"]["sha256"],
                      created_at=datetime.now(UTC).isoformat(), primary_metric="average_precision",
                      inference="saved coefficients/transforms/calibration only; no fitting, retuning, or cohort-dependent scaling",
                      baseline_definitions={"expression": "expression_tpm" if "expression_tpm" in registry.get_object(model_id)["feature_names"] else "expression_decile",
                                            "binding": "binding_ic50_nm", "presentation": "presentation_percentile"})
        registry.put_object(protocol_id, "external_plan", result)
        return result
    except Exception:
        registry.db.rollback()
        raise


def check_plan(registry, protocol_id):
    plan = registry.get_object(protocol_id, "external_plan")
    if plan["code_fingerprint"] != fingerprint():
        raise ValidationError("external analytical code changed after protocol lock")
    latest = audit(registry, plan["model_id"], plan["test_id"], plan["protocol"])
    for key in ("model_digest", "test_digest", "reference_digests"):
        if latest[key] != plan[key]:
            raise ValidationError("model, cohort, or inspected reference inventory changed after protocol lock")
    if latest["blockers"]:
        raise ValidationError("cohort no longer passes locked overlap/QC requirements")
    return plan


def freeze(registry, protocol_id, run_id):
    _identifier(run_id, "run_id")
    if len(run_id) > 70:
        raise ValidationError("external run ID must have at most 70 characters")
    registry.db.execute("BEGIN IMMEDIATE")
    try:
        plan = check_plan(registry, protocol_id)
        model, _ = load_model(registry, plan["model_id"])
        target, _ = registry.dataset(plan["test_id"])
        scores = modeling.probabilities(target["records"], model)
        if len(scores) != len(target["records"]) or any(not math.isfinite(p) or not 0 <= p <= 1 for p in scores):
            raise ValidationError("invalid fixed-model prediction")
        import numpy
        import scipy
        result = {"format": FORMAT, "external_protocol_id": protocol_id, "external_protocol_digest": digest(plan),
                  "model_id": plan["model_id"], "model_digest": plan["model_digest"], "test_id": plan["test_id"],
                  "test_digest": plan["test_digest"], "source_sha256": plan["source_sha256"],
                  "purpose": plan["protocol"]["purpose"], "code_fingerprint": fingerprint(),
                  "created_at": datetime.now(UTC).isoformat(), "model_refit": False,
                  "runtime_versions": {"numpy": numpy.__version__, "scipy": scipy.__version__},
                  "predictions": [{**row, "probability": probability} for row, probability in zip(target["records"], scores)],
                  "score_semantics": "source-specific research model output; not treatment response, safety, or cure probability"}
        # Labels stay null in the dataset contract. No outcomes file is opened.
        registry.put_object(run_id, "predictions", result)
        return result
    except Exception:
        registry.db.rollback()
        raise


def outcome_preflight(registry, run_id):
    frozen = registry.get_object(run_id, "predictions")
    if frozen.get("format") != FORMAT:
        raise ValidationError("run was not frozen with the external runner")
    plan = check_plan(registry, frozen["external_protocol_id"])
    if frozen["external_protocol_digest"] != digest(plan) or any(
        frozen[key] != plan[key] for key in ("model_digest", "test_digest", "source_sha256", "code_fingerprint")):
        raise ValidationError("frozen external predictions do not match protocol/model/cohort")
    target, _ = registry.dataset(frozen["test_id"])
    if [{k: row[k] for k in target["records"][0]} for row in frozen["predictions"]] != target["records"]:
        raise ValidationError("frozen candidate identities/features differ from registered source")
    return frozen, plan, target


def validate_outcomes(document, target, missing_policy):
    document = object_value(document, "external outcomes")
    if set(document) != {"dataset_id", "unit", "endpoint", "assay_method", "records"}:
        raise ValidationError("outcomes require dataset_id, unit, endpoint, assay_method, records")
    for key in ("dataset_id", "unit", "endpoint", "assay_method"):
        if document[key] != target[key]:
            raise ValidationError("outcome cohort/assay metadata mismatch: " + key)
    records = document["records"]
    if not isinstance(records, list) or len(records) != len(target["records"]):
        raise ValidationError("outcomes must include every frozen row; explicit null for unknown outcomes")
    by_id = {}
    keys = {"record_id", "subject_id", "peptide", "hla_allele", "assay_context", "label"}
    for row in records:
        if not isinstance(row, dict) or set(row) != keys:
            raise ValidationError("outcome record fields differ from the identity/label contract")
        label = row["label"]
        if type(label) is not bool and not (label is None and missing_policy == "screened_only"):
            raise ValidationError("outcomes must be boolean; null allowed only by a prelocked screened_only protocol")
        identifier = row["record_id"]
        if not isinstance(identifier, str) or identifier in by_id:
            raise ValidationError("invalid or duplicate outcome ID")
        by_id[identifier] = row
    if set(by_id) != {r["record_id"] for r in target["records"]}:
        raise ValidationError("outcome IDs differ from frozen candidates")
    for row in target["records"]:
        if any(by_id[row["record_id"]][key] != row[key] for key in keys - {"label"}):
            raise ValidationError("outcome patient, sequence, HLA, or mutation context mismatch")
    return by_id


def verify_report_artifact(registry, report):
    """The historical registry verifier checks datasets, not new outcome snapshots."""
    checksum = report.get("outcome_artifact_sha256") if isinstance(report, dict) else None
    if checksum is not None:
        import re
        if not isinstance(checksum, str) or not re.fullmatch("[a-f0-9]{64}", checksum):
            raise ValidationError("invalid outcome artifact digest")
        path = registry.root / "sources" / checksum
        if path.is_symlink() or file_digest(path) != checksum:
            raise ValidationError("external outcome snapshot changed after evaluation")


def evaluate(registry, run_id, outcomes_path: Path):
    from .metrics import summarize
    # Validate the frozen run BEFORE accessing outcomes. The transaction prevents
    # concurrent renamed-source reveals through this runner from racing.
    registry.db.execute("BEGIN IMMEDIATE")
    try:
        frozen, plan, target = outcome_preflight(registry, run_id)
        checksum = file_digest(outcomes_path)
        destination = registry.root / "sources" / checksum
        if destination.exists():
            if destination.is_symlink() or file_digest(destination) != checksum:
                raise ValidationError("outcome source snapshot integrity failure")
        else:
            with outcomes_path.open("rb") as source, destination.open("xb") as output:
                shutil.copyfileobj(source, output)
            if file_digest(destination) != checksum:
                raise ValidationError("outcome file changed while snapshotting")
        receipt = [{"format": FORMAT + "-outcome-access", "outcome_artifact_sha256": checksum}]
        # Mark inspected even if JSON parsing or later outcome matching fails.
        # The reveal digest commits this artifact receipt, not inferred labels.
        registry.reveal_once(target["dataset_id"], run_id, receipt)
    except Exception:
        registry.db.rollback()
        raise
    try:
        document = load_json(destination.read_text(encoding="utf-8"))
        outcomes = validate_outcomes(document, target, plan["protocol"]["missing_outcomes"])
        report = summarize(frozen, plan, outcomes)
        report.update(outcome_artifact_sha256=checksum, outcomes_digest=digest(document),
                      outcome_access_receipt_digest=digest(receipt), frozen_prediction_digest=digest(frozen),
                      run_id=run_id, external_protocol_id=frozen["external_protocol_id"],
                      model_digest=frozen["model_digest"], external_protocol_digest=digest(plan))
        registry.put_object(run_id + "-evaluation", "evaluation", report)
        return report
    except Exception as exc:
        registry.put_object(run_id + "-failure", "external_failure", {
            "run_id": run_id, "status": "outcomes_opened_analysis_failed", "outcome_artifact_sha256": checksum,
            "reason": str(exc), "cohort_now_inspected": True})
        raise
