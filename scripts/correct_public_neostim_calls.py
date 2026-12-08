"""Apply published yes/no codes to the unchanged NEO-STIM nominations."""

from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from evaluate_public_neostim import OUT, PLAN, SOURCE_HASH, WORK, compare, norm, sheet, unit_key, verify_freeze


def status(row):
    primary, frequency, secondary, _, alternate_peptide = row[10:15]
    if alternate_peptide and alternate_peptide != row[1]:
        return "indeterminate"
    if norm(primary) == "YES(CD8)":
        return "positive"
    if norm(secondary) not in {"", "NA", "N/A", "NT", "BDL", "NONE", "-"}:
        return "indeterminate"
    if norm(primary) == "NO" or norm(frequency) == "BDL":
        return "negative"
    if norm(primary) == "NT" or norm(frequency) == "NT":
        return "not_tested"
    return "indeterminate"


def collapse(counts):
    if counts["positive"]:
        return "positive"
    if counts["negative"]:
        return "negative"
    if counts["not_tested"] and not counts["indeterminate"]:
        return "not_tested"
    return "indeterminate"


def main():
    verify_freeze()
    first = compare.load(OUT / "evaluation.json")
    expected = first["raw_primary_call_categories_in_nominated_wells"]
    if set(expected) != {"NO", "YES(CD8)"}:
        raise ValueError("Unexpected source labels in the frozen comparison")
    key = compare.load(WORK / "frozen_key.json")
    selected = {tuple(key["unit_mapping"][entry["unit_ref"]]): entry for entry in key["entries"]}
    event = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "source_sha256": SOURCE_HASH,
        "freeze_receipt_sha256": compare.digest(OUT / "freeze_receipt.json"),
        "initial_evaluation_sha256": compare.digest(OUT / "evaluation.json"),
        "corrected_evaluator_sha256": compare.digest(Path(__file__)),
        "reason": "Initial parser failed closed on publication-specific codes. Explicit NO means no response detected in an assessed well and YES(CD8) means CD8 response detected. The original nominations, assay unit identity checks and any-positive-across-wells rule are unchanged.",
        "changes_to_models_or_nominations": False,
    }
    compare.atomic_json(OUT / "outcome_mapping_amendment.json", event)
    wells = defaultdict(Counter)
    source_counts = Counter()
    for row in sheet("Research scale"):
        if row[9] is None or unit_key(row) not in selected:
            continue
        blind_id = selected[unit_key(row)]["blind_id"]
        source_counts[norm(row[10])] += 1
        wells[blind_id][status(row)] += 1
    if dict(source_counts) != expected:
        raise ValueError("Outcome source records differ from the initial read")
    calls = {r["blind_id"]: {"status": collapse(wells[r["blind_id"]])} for r in key["entries"]}
    compare.atomic_json(WORK / "corrected_locked_calls.json", {"amendment": event, "calls": calls})
    patients = compare.patient_outcomes(key, calls)
    ordered = [patients[p] for p in sorted(patients)]
    n = len(ordered)
    arms = {arm: sum((p[arm] for p in ordered), Counter()) for arm in compare.ARMS}
    differences = [p["challenger"]["positive"] - p["binding_only"]["positive"] for p in ordered]
    for arm in compare.ARMS:
        direct = Counter(calls[r["blind_id"]]["status"] for r in key["entries"] if arm in r["rank"])
        if direct != arms[arm] or sum(direct.values()) != n * PLAN["k"]:
            raise ValueError("Independent counting disagrees with paired counts")
    rank_data = compare.load(WORK / "el_ranks.json")
    report = {
        **{f: first[f] for f in ["scope", "comparison", "candidate_pairs_before_rank_qc",
            "candidate_pairs_with_el_rank", "patients", "k_per_model", "nominated_union",
            "shared_nominations", "overlap", "plan"]},
        "patients_in_public_source": len(key["eligibility_audit"]),
        "failed_rank_request_groups": len(rank_data["unavailable"]),
        "successful_rank_request_groups": len(rank_data["response_hashes"]),
        "arm_status_counts": {arm: dict(counts) for arm, counts in arms.items()},
        "union_status_counts": dict(Counter(r["status"] for r in calls.values())),
        "mean_confirmed_hit_gain_per_patient": sum(differences) / n,
        "patients_challenger_better_tied_worse": [
            sum(x > 0 for x in differences), sum(x == 0 for x in differences), sum(x < 0 for x in differences)
        ],
        "paired_gain_range_with_unresolved_units": [
            sum(row["gain_low"] for row in ordered) / n,
            sum(row["gain_high"] for row in ordered) / n,
        ],
        "descriptive_patient_bootstrap_interval_95": compare.bootstrap(ordered),
        "outcome_mapping_amendment": event,
        "corrected_call_lock_sha256": compare.digest(WORK / "corrected_locked_calls.json"),
        "per_patient": patients,
        "interpretation": "Restricted retrospective rehearsal. Candidate-pool selection, assay stimulation, incomplete rank coverage, unusually high shortlist overlap and sample size limit inference.",
        "verification": "Frozen input hashes verified. Each model nominated exactly ten units per included patient. Independent direct counts matched paired counts. Published replicate wells were aggregated only within their matching patient/peptide/HLA unit.",
    }
    compare.atomic_json(OUT / "corrected_evaluation.json", report)
    for field in ("patients", "shared_nominations", "arm_status_counts",
                  "mean_confirmed_hit_gain_per_patient", "descriptive_patient_bootstrap_interval_95"):
        print(field, report[field])


if __name__ == "__main__":
    main()
