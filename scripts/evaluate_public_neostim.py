"""Join public assay outcomes after checking the sealed retrospective nominations."""

from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path

from run_public_neostim import OUT, PLAN, ROOT, SOURCE, SOURCE_HASH, WORK, compare, sheet, unit_key


def verify_freeze():
    receipt = compare.load(OUT / "freeze_receipt.json")
    files = {
        "runner": Path(__file__).with_name("run_public_neostim.py"),
        "evaluator": Path(__file__),
        "workflow": Path(compare.__file__),
        "ranks": WORK / "el_ranks.json",
        "candidate_features": WORK / "candidates.json",
        "key": WORK / "frozen_key.json",
        "blinded_list": OUT / "blinded_list.json",
    }
    for name, path in files.items():
        if compare.digest(path) != receipt["hashes"][name]:
            raise ValueError(f"Changed frozen artifact: {name}")
    if (receipt["hashes"]["plan"] != compare.sha(compare.canonical(PLAN))
            or receipt["weights_sha256"] != compare.WEIGHTS_HASH
            or compare.digest(SOURCE) != SOURCE_HASH):
        raise ValueError("Plan, weights or publication data changed")
    compare.models()


def norm(value):
    return str(value or "").strip().upper().replace(" ", "")


def classify(row):
    """Ignore ambiguous calls and secondary epitopes instead of guessing their HLA."""
    primary, freq, other, other_freq, best = row[10:15]
    if best and best != row[1]:
        return "indeterminate"
    call = norm(primary)
    if call in {"CD8", "CD8+", "CD8+ANDCD4+", "CD4+ANDCD8+", "CD4+/CD8+", "CD8+/CD4+"}:
        return "positive"
    if norm(other) not in {"", "NA", "N/A", "NT", "BDL", "NONE", "-"}:
        return "indeterminate"
    if call in {"BDL", "BELOWDETECTIONLIMIT"} or norm(freq) in {"BDL", "BELOWDETECTIONLIMIT"}:
        return "negative"
    if call == "NT" or norm(freq) == "NT":
        return "not_tested"
    return "indeterminate"


def overlap(key):
    current = {unit: mapping[1] for unit, mapping in key["unit_mapping"].items()}
    cache = ROOT / "work/assay_development_v04_20261123"
    previous = set()
    for archive in sorted(cache.glob("Muller-*.json.gz")):
        with gzip.open(archive, "rt") as stream:
            previous.update(row["peptide"] for row in json.load(stream))
    former = ROOT / "outputs/assay_ranker_v03_20261123/predictions.json"
    previous.update(row["peptide"] for row in compare.load(former)["rows"])
    il = {p.replace("I", "L") for p in previous}
    exact = {unit for unit, peptide in current.items() if peptide in previous}
    equivalent = {unit for unit, peptide in current.items() if peptide.replace("I", "L") in il}
    return exact, equivalent


def main():
    verify_freeze()
    key = compare.load(WORK / "frozen_key.json")
    selected = {tuple(key["unit_mapping"][entry["unit_ref"]]): entry for entry in key["entries"]}
    exact, equivalent = overlap(key)
    compare.atomic_json(OUT / "outcome_access.json", {
        "utc": datetime.now(timezone.utc).isoformat(),
        "freeze_receipt_sha256": compare.digest(OUT / "freeze_receipt.json"),
        "evaluator_sha256": compare.digest(Path(__file__)),
        "scope": "Begin joining public research-scale assay columns after the local nomination freeze.",
    })
    well_outcomes = defaultdict(Counter)
    categories = Counter()
    for row in sheet("Research scale"):
        seq_key = unit_key(row)
        if seq_key not in selected:
            continue
        entry = selected[seq_key]
        if row[9] is None:
            continue
        categories[norm(row[10]) or "(empty)"] += 1
        well_outcomes[entry["blind_id"]][classify(row)] += 1
    calls = {}
    for entry in key["entries"]:
        blind_id = entry["blind_id"]
        counts = well_outcomes[blind_id]
        if counts["positive"]:
            status = "positive"
        elif counts["negative"]:
            status = "negative"
        elif sum(counts.values()) and not counts["indeterminate"]:
            status = "not_tested"
        else:
            status = "indeterminate"
        calls[blind_id] = {"status": status, "well_counts": dict(counts)}
    compare.atomic_json(WORK / "locked_calls.json", {
        "source_sha256": SOURCE_HASH, "freeze_sha256": compare.digest(OUT / "freeze_receipt.json"),
        "calls": calls,
    })
    patients = compare.patient_outcomes(key, calls)
    n, k = len(patients), PLAN["k"]
    arms = {
        arm: sum((row[arm] for row in patients.values()), Counter()) for arm in compare.ARMS
    }
    for counts in arms.values():
        if sum(counts.values()) != n * k:
            raise ValueError("Expected a full fixed-size nomination list in each arm")
    differences = [
        row["challenger"]["positive"] - row["binding_only"]["positive"] for row in patients.values()
    ]
    report = {
        "scope": PLAN["purpose"], "comparison": "retrospective_exploratory",
        "candidate_pairs_before_rank_qc": len(key["unit_mapping"]),
        "candidate_pairs_with_el_rank": len(compare.load(WORK / "el_ranks.json")["ranks"]),
        "patients": n, "k_per_model": k,
        "nominated_union": len(calls),
        "shared_nominations": sum(row["shared_nominations"] for row in patients.values()),
        "pooled_union_calls": dict(Counter(row["status"] for row in calls.values())),
        "arm_status_counts": {arm: dict(counts) for arm, counts in arms.items()},
        "mean_confirmed_hit_gain_per_patient": sum(differences) / n,
        "patients_challenger_better_tied_worse": [
            sum(x > 0 for x in differences), sum(x == 0 for x in differences), sum(x < 0 for x in differences)
        ],
        "paired_gain_range_with_unresolved_units": [
            sum(row["gain_low"] for row in patients.values()) / n,
            sum(row["gain_high"] for row in patients.values()) / n,
        ],
        "descriptive_patient_bootstrap_interval_95": compare.bootstrap(list(patients.values())),
        "overlap": {
            "exact_peptide_matches_in_prior_panels": len(exact),
            "il_equivalent_including_exact": len(equivalent),
            "nominated_exact_matches": sum(e["unit_ref"] in exact for e in key["entries"]),
            "nominated_il_equivalents_including_exact": sum(e["unit_ref"] in equivalent for e in key["entries"]),
        },
        "raw_primary_call_categories_in_nominated_wells": dict(categories),
        "per_patient": patients,
        "plan": PLAN,
        "result_lock_sha256": compare.digest(WORK / "locked_calls.json"),
        "verification": "Verified original weights and nomination receipts, correct fixed budgets, deduplicated panel, response join by original patient-peptide-HLA key.",
    }
    compare.atomic_json(OUT / "evaluation.json", report)
    print(json.dumps({k: v for k, v in report.items() if k not in {"per_patient", "plan"}}, indent=2))


if __name__ == "__main__":
    main()
