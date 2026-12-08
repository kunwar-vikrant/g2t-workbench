"""Freeze, blind and compare two previously fitted human tumor assay rankers."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import secrets
import tempfile


HERE = Path(__file__).resolve().parent
WEIGHTS_HASH = "6c4414725b32aa3be2f682e6e4b5bd7818a75909217f2fee69633f8fec422097"
ARMS = ("challenger", "binding_only")
STATUSES = ("positive", "negative", "indeterminate", "failed", "not_tested")
INTERPRETABLE = frozenset(("positive", "negative"))
PLAN_FIELDS = (
    "study_id", "mode", "species", "cohort_id", "eligibility_rule_ref",
    "candidate_pool_ref", "donor_overlap_review_ref", "el_predictor_ref",
    "expression_method_ref", "expression_review_ref", "assay_endpoint_ref",
    "assay_call_rule_ref", "analysis_design_ref", "target_patients",
    "min_mean_gain", "min_interpretable_fraction", "k",
)
RESULT_FIELDS = ("blind_id", "status", "assay_batch_ref", "reason_code")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    return sha(path.read_bytes())


def canonical(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def unique_object(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON key")
    return result


def load_bytes(data):
    return json.loads(data, object_pairs_hook=unique_object)


def load(path):
    return load_bytes(path.read_bytes())


def fields(obj, names, context):
    if not isinstance(obj, dict) or obj.keys() != set(names):
        raise ValueError(f"{context} must have exactly these fields: {', '.join(names)}")


def token(value, name):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,79}", value, re.ASCII):
        raise ValueError(f"{name} must be an opaque reference of 1–80 characters")
    return value


def number(value, lower, upper, name):
    if type(value) not in (int, float) or not lower <= value <= upper or not math.isfinite(value):
        raise ValueError(f"{name} is outside its finite numeric range")
    return value


def now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, obj):
    """Publish a complete file and fail on a concurrent or repeated write."""
    data = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False).encode() + b"\n"
    fd, temporary = tempfile.mkstemp(dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)
    finally:
        os.unlink(temporary)


def models():
    raw = (HERE / "weights.json").read_bytes()
    if sha(raw) != WEIGHTS_HASH:
        raise ValueError("weights do not match the frozen v04 export")
    return load_bytes(raw)


def sigmoid(value):
    if value >= 0:
        return 1 / (1 + math.exp(-value))
    exponent = math.exp(value)
    return exponent / (1 + exponent)


def rank_scores(weights, el_percentile, expression):
    """Evaluate the same raw scores as v04 on finite, complete inputs."""
    el = math.log10(el_percentile + 0.001)
    expr = math.log1p(expression)
    baseline = weights["binding_only"]
    challenger = weights["challenger"]
    clipped = [
        min(max(value, lo), hi)
        for value, lo, hi in zip((el, expr), challenger["lower"], challenger["upper"])
    ]
    scores = {}
    for arm, model, values in (
        ("challenger", challenger, clipped + [0.0, 0.0]),
        ("binding_only", baseline, [el, 0.0]),
    ):
        eta = model["intercept"] + sum(
            coefficient * ((value - mean) / scale)
            for coefficient, value, mean, scale in zip(
                model["coef"], values, model["mean"], model["scale"]
            )
        )
        scores[arm] = sigmoid(eta)
    return scores


def check_plan(plan):
    fields(plan, PLAN_FIELDS, "study plan")
    if plan["species"] != "human" or plan["mode"] not in ("demo", "prospective"):
        raise ValueError("expected a human study in demo or prospective mode")
    for name in PLAN_FIELDS:
        if name not in {"target_patients", "min_mean_gain", "min_interpretable_fraction", "k"}:
            token(plan[name], name)
            if plan["mode"] == "prospective" and plan[name].startswith("DEMO"):
                raise ValueError("replace all demo references for a prospective run")
    for name, lo, hi in (("k", 1, 100), ("target_patients", 2, 1_000_000)):
        if type(plan[name]) is not int or not lo <= plan[name] <= hi:
            raise ValueError(f"{name} must be an integer in [{lo}, {hi}]")
    number(plan["min_mean_gain"], 0, plan["k"], "min_mean_gain")
    if plan["min_mean_gain"] >= plan["k"]:
        raise ValueError("min_mean_gain must be less than k")
    number(plan["min_interpretable_fraction"], 0, 1, "min_interpretable_fraction")
    if not plan["min_interpretable_fraction"]:
        raise ValueError("min_interpretable_fraction must be positive")


def nominations(plan, candidates, weights):
    fields(candidates, ("study_id", "patients"), "candidate inventory")
    if candidates["study_id"] != plan["study_id"] or not isinstance(candidates["patients"], list):
        raise ValueError("candidate study ID must match, with a patients array")
    seen_patients, seen_units = set(), set()
    entries, exclusions = [], []
    k = plan["k"]
    for patient in candidates["patients"]:
        fields(patient, ("subject_ref", "units"), "patient")
        subject = token(patient["subject_ref"], "subject_ref")
        if subject in seen_patients or not isinstance(patient["units"], list):
            raise ValueError("expected distinct subjects with units arrays")
        seen_patients.add(subject)
        scored, missing = [], 0
        for unit in patient["units"]:
            fields(unit, ("unit_ref", "el_percentile", "expression"), "candidate unit")
            ref = token(unit["unit_ref"], "unit_ref")
            if ref in seen_units:
                raise ValueError("candidate unit references must be globally unique")
            seen_units.add(ref)
            el, expression = unit["el_percentile"], unit["expression"]
            if el is not None:
                number(el, 0, 100, "el_percentile")
            if expression is not None:
                number(expression, 0, math.inf, "expression")
            if el is None or expression is None:
                missing += 1
                continue
            scores = rank_scores(weights, el, expression)
            tie = sha(canonical(["g2t-blinded-v1", plan["study_id"], subject, ref]))
            scored.append((ref, scores, tie))
        exclusions.append({
            "subject_ref": subject,
            "units_missing_features": missing,
            "units_eligible": len(scored),
            "patient_excluded_below_k": len(scored) < k,
        })
        if len(scored) < k:
            continue
        selected = {}
        for arm in ARMS:
            order = sorted(scored, key=lambda row: (-row[1][arm], row[2], row[0]))
            for rank, (ref, scores, _) in enumerate(order[:k], 1):
                row = selected.setdefault(ref, {"rank": {}, "score": scores})
                row["rank"][arm] = rank
        for ref, details in sorted(selected.items()):
            entries.append({
                "blind_id": "b_" + secrets.token_hex(16),
                "unit_ref": ref,
                "subject_ref": subject,
                **details,
            })
    if not entries:
        raise ValueError("no patient has k eligible candidates")
    if len({row["blind_id"] for row in entries}) != len(entries):
        raise ValueError("blind ID collision, retry freeze")
    secrets.SystemRandom().shuffle(entries)
    return entries, exclusions


def freeze(plan_path, candidates_path, run):
    plan_raw, candidate_raw = plan_path.read_bytes(), candidates_path.read_bytes()
    plan, candidates = load_bytes(plan_raw), load_bytes(candidate_raw)
    check_plan(plan)
    weights = models()
    entries, exclusions = nominations(plan, candidates, weights)
    run.mkdir(mode=0o700)
    private, lab = run / "private", run / "lab"
    private.mkdir(mode=0o700)
    lab.mkdir(mode=0o700)
    run_id = "r_" + secrets.token_hex(16)
    metadata = {"study_id": plan["study_id"], "run_id": run_id, "mode": plan["mode"]}
    public_list = {
        **metadata,
        "assay_endpoint_ref": plan["assay_endpoint_ref"],
        "assay_call_rule_ref": plan["assay_call_rule_ref"],
        "units": [{k: row[k] for k in ("blind_id", "unit_ref")} for row in entries],
    }
    template = {
        **metadata,
        "results": [
            {"blind_id": row["blind_id"], "status": None, "assay_batch_ref": None, "reason_code": None}
            for row in entries
        ],
    }
    atomic_json(private / "arm_key.json", {
        **metadata, "plan": plan, "entries": entries, "eligibility_audit": exclusions,
    })
    atomic_json(lab / "assay_list.json", public_list)
    atomic_json(lab / "results_template.json", template)
    (lab / "START_HERE.txt").write_bytes((HERE / "lab_instructions.txt").read_bytes())
    files = (
        "private/arm_key.json", "lab/assay_list.json", "lab/results_template.json",
        "lab/START_HERE.txt",
    )
    receipt = {
        **metadata, "sealed_utc": now(), "code_sha256": digest(Path(__file__)),
        "weights_sha256": WEIGHTS_HASH, "original_model_sha256": weights["source_sha256"],
        "input_plan_sha256": sha(plan_raw), "input_candidates_sha256": sha(candidate_raw),
        "files": {name: digest(run / name) for name in files},
    }
    atomic_json(lab / "freeze_receipt.json", receipt)
    print(f"Frozen {run_id}. Lab handoff: {lab}. Keep {private} with the coordinator.")


def verify_freeze(run, expected_receipt_hash):
    raw = (run / "lab/freeze_receipt.json").read_bytes()
    if sha(raw) != expected_receipt_hash:
        raise ValueError("freeze receipt differs from the independently held checksum")
    receipt = load_bytes(raw)
    if receipt["code_sha256"] != digest(Path(__file__)) or receipt["weights_sha256"] != WEIGHTS_HASH:
        raise ValueError("scoring code or weights differ from freeze")
    models()
    for name, expected in receipt["files"].items():
        if digest(run / name) != expected:
            raise ValueError(f"frozen file changed: {name}")
    return receipt


def check_results(results, lab_list):
    fields(results, ("study_id", "run_id", "mode", "results"), "results")
    for name in ("study_id", "run_id", "mode"):
        if results[name] != lab_list[name]:
            raise ValueError(f"results {name} does not match the issued list")
    expected = {row["blind_id"] for row in lab_list["units"]}
    returned = {}
    if not isinstance(results["results"], list):
        raise ValueError("results must be an array")
    for row in results["results"]:
        fields(row, RESULT_FIELDS, "result row")
        blind_id = token(row["blind_id"], "blind_id")
        if blind_id not in expected or blind_id in returned:
            raise ValueError("unknown or duplicate result ID")
        status = row["status"]
        if status not in STATUSES:
            raise ValueError("enter a final status for every issued ID")
        if status != "not_tested" or row["assay_batch_ref"] is not None:
            token(row["assay_batch_ref"], "assay_batch_ref")
        if status not in INTERPRETABLE or row["reason_code"] is not None:
            token(row["reason_code"], "reason_code")
        returned[blind_id] = row
    if expected != returned.keys():
        raise ValueError("return one result for every issued ID, including not_tested")
    return returned


def lock_results(run, expected_receipt_hash, path):
    verify_freeze(run, expected_receipt_hash)
    raw = path.read_bytes()
    results = load_bytes(raw)
    check_results(results, load(run / "lab/assay_list.json"))
    atomic_json(run / "private/results_lock.json", {
        "locked_utc": now(), "receipt_sha256": expected_receipt_hash,
        "returned_file_sha256": sha(raw), "canonical_results_sha256": sha(canonical(results)),
        "results": results,
    })
    print("Blinded results locked. Record the lock receipt SHA-256 before analyzing.")


def patient_outcomes(key, returned):
    patients = {}
    for row in key["entries"]:
        patient = patients.setdefault(row["subject_ref"], {
            **{arm: Counter() for arm in ARMS},
            "shared_nominations": 0, "gain_low": 0, "gain_high": 0,
        })
        status = returned[row["blind_id"]]["status"]
        for arm in row["rank"]:
            patient[arm][status] += 1
        if len(row["rank"]) == 2:
            patient["shared_nominations"] += 1
        elif "challenger" in row["rank"]:
            patient["gain_low"] += int(status == "positive")
            patient["gain_high"] += int(status != "negative")
        else:
            patient["gain_low"] -= int(status != "negative")
            patient["gain_high"] -= int(status == "positive")
    return patients


def percentile(sorted_values, q):
    index = (len(sorted_values) - 1) * q
    lo, hi = math.floor(index), math.ceil(index)
    return sorted_values[lo] + (index - lo) * (sorted_values[hi] - sorted_values[lo])


def bootstrap(patients):
    """Sample patients, keeping both arms and all unresolved units paired."""
    if len(patients) < 2:
        return None
    rng = random.Random(9041)
    bounds = [(item["gain_low"], item["gain_high"]) for item in patients]
    lows, highs = [], []
    n = len(bounds)
    for _ in range(5000):
        sample = [bounds[rng.randrange(n)] for _ in bounds]
        lows.append(sum(low for low, _ in sample) / n)
        highs.append(sum(high for _, high in sample) / n)
    return [percentile(sorted(lows), 0.025), percentile(sorted(highs), 0.975)]


def analyze(run, expected_receipt_hash, expected_lock_hash):
    verify_freeze(run, expected_receipt_hash)
    raw = (run / "private/results_lock.json").read_bytes()
    if sha(raw) != expected_lock_hash:
        raise ValueError("outcome lock differs from the independently held checksum")
    lock = load_bytes(raw)
    if lock["receipt_sha256"] != expected_receipt_hash:
        raise ValueError("outcome lock belongs to a different freeze")
    results = lock["results"]
    if sha(canonical(results)) != lock["canonical_results_sha256"]:
        raise ValueError("outcome lock payload changed")
    returned = check_results(results, load(run / "lab/assay_list.json"))
    key = load(run / "private/arm_key.json")
    plan = key["plan"]
    patients = patient_outcomes(key, returned)
    per_patient = [patients[subject] for subject in sorted(patients)]
    n, k = len(per_patient), plan["k"]
    totals = {arm: sum((p[arm] for p in per_patient), Counter()) for arm in ARMS}
    fractions = {
        arm: sum(totals[arm][s] for s in INTERPRETABLE) / (n * k) for arm in ARMS
    }
    shared = sum(p["shared_nominations"] for p in per_patient)
    interval = bootstrap(per_patient)
    gain = (totals["challenger"]["positive"] - totals["binding_only"]["positive"]) / n
    reasons = []
    if n < plan["target_patients"]:
        reasons.append("enrollment_below_target")
    if min(fractions.values()) < plan["min_interpretable_fraction"]:
        reasons.append("interpretable_fraction_below_threshold")
    if not interval or interval[0] <= plan["min_mean_gain"]:
        reasons.append("gain_not_established_at_prespecified_margin")
    outcome = {
        "study_id": plan["study_id"], "run_id": key["run_id"], "mode": plan["mode"],
        "freeze_receipt_sha256": expected_receipt_hash, "results_lock_sha256": expected_lock_hash,
        "planned_patients": plan["target_patients"], "patients_ranked": n, "k_per_arm": k,
        "patients_screened": len(key["eligibility_audit"]),
        "reported_union_units": len(returned), "shared_nominations": shared,
        "arm_status_counts": {arm: {s: totals[arm][s] for s in STATUSES} for arm in ARMS},
        "interpretable_fractions": fractions, "observed_positive_gain_per_patient": gain,
        "gain_range_with_unresolved_units": [
            sum(p["gain_low"] for p in per_patient) / n,
            sum(p["gain_high"] for p in per_patient) / n,
        ],
        "paired_patient_bootstrap_percentile_interval": interval,
        "bootstrap_draws": 5000, "bootstrap_seed": 9041,
        "minimum_mean_gain": plan["min_mean_gain"],
        "minimum_interpretable_fraction": plan["min_interpretable_fraction"],
        "comparison": "demo_only" if plan["mode"] == "demo" else (
            "criterion_met" if not reasons else "criterion_not_established"
        ),
        "criterion_flags": reasons, "per_patient": patients,
    }
    atomic_json(run / "private/analysis.json", outcome)
    print(f"Paired result written to {run / 'private/analysis.json'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("freeze")
    command.add_argument("--plan", type=Path, required=True)
    command.add_argument("--candidates", type=Path, required=True)
    commands.add_parser("receipt")
    command = commands.add_parser("lock-results")
    command.add_argument("--results", type=Path, required=True)
    command.add_argument("--receipt-sha256", required=True)
    commands.add_parser("lock-digest")
    command = commands.add_parser("analyze")
    command.add_argument("--receipt-sha256", required=True)
    command.add_argument("--lock-sha256", required=True)
    for command in commands.choices.values():
        command.add_argument("--run", type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.command == "freeze":
            freeze(args.plan, args.candidates, args.run)
        elif args.command == "receipt":
            print(digest(args.run / "lab/freeze_receipt.json"))
        elif args.command == "lock-results":
            lock_results(args.run, args.receipt_sha256, args.results)
        elif args.command == "lock-digest":
            print(digest(args.run / "private/results_lock.json"))
        else:
            analyze(args.run, args.receipt_sha256, args.lock_sha256)
    except (ValueError, OSError, TypeError, OverflowError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
