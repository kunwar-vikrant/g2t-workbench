"""Recover missing ranks and replay the frozen NEO-STIM comparison."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import io
from pathlib import Path
import subprocess
import time
from urllib.parse import urlencode

from correct_public_neostim_calls import collapse, status
from evaluate_public_neostim import overlap, verify_freeze
from run_public_neostim import (
    OUT, PLAN, SITE, SOURCE_HASH, STUDY, WORK, compare, lookup_input, sheet, unit_key,
    unit_ref,
)

NEW_WORK = WORK / "full_replay"
NEW_OUT = OUT / "full_replay"
CONTROL = ("ARFTGIKTA", "HLA-A*01:01", 39.0)  # Published IEDB API example.


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def predict_batch(hla, peptides):
    length = len(peptides[0])
    if any(len(p) != length for p in peptides):
        raise ValueError("Mixed lengths in EL request")
    query = peptides[0] if len(peptides) == 1 else "\n".join(
        f">item{i}\n{peptide}" for i, peptide in enumerate(peptides, 1)
    )
    payload = urlencode({
        "method": "netmhcpan_el", "method_version": "4.1",
        "allele": hla, "length": length, "sequence_text": query,
    }).encode()
    response = subprocess.run(
        ["curl", "-sS", "--max-time", "25", "--write-out", "\n%{http_code}",
         "--data-binary", "@-", SITE],
        input=payload, capture_output=True, check=True,
    )
    body, code = response.stdout.rsplit(b"\n", 1)
    code = int(code)
    if code != 200:
        return None, {"http_status": code, "response_sha256": compare.sha(body)}
    results = {}
    for row in csv.DictReader(io.StringIO(body.decode()), delimiter="\t"):
        if row["allele"] != hla or int(row["length"]) != length:
            raise ValueError("IEDB response allele or length differs from request")
        peptide = row["peptide"]
        if peptide in results:
            raise ValueError("Duplicate IEDB result")
        results[peptide] = compare.number(float(row["percentile_rank"]), 0, 100, "EL rank")
    if set(results) != set(peptides):
        raise ValueError("IEDB result peptide keys differ from the request")
    return results, {"http_status": code, "response_sha256": compare.sha(body)}


def prior_ranks():
    verify_freeze()
    data = compare.load(WORK / "el_ranks.json")
    if data["method"] != "netmhcpan_el-4.1" or data["source"] != SITE:
        raise ValueError("Original EL method changed")
    return data["ranks"]


def groups_for_missing(values, existing):
    grouped = defaultdict(list)
    for key in values:
        if unit_ref(key) not in existing:
            grouped[(key[2], len(key[1]))].append(key)
    return grouped


def batch_filename(hla, length):
    return NEW_WORK / f"batch_{hla.translate(str.maketrans('*:', '__'))}_{length}.json"


def recover():
    NEW_WORK.mkdir(exist_ok=True)
    values, _ = lookup_input()
    existing = prior_ranks()
    control_peptide, control_hla, expected = CONTROL
    control, metadata = predict_batch(control_hla, [control_peptide])
    if control is None or control[control_peptide] != expected:
        raise ValueError(f"IEDB control request did not reproduce: {metadata['http_status']}")
    control_path = NEW_WORK / "public_control.json"
    if not control_path.exists():
        compare.atomic_json(control_path, {**metadata, "verified_rank": expected})
    groups = groups_for_missing(values, existing)
    consecutive_access_errors = 0
    errors = {}
    for index, ((hla, length), keys) in enumerate(sorted(groups.items()), 1):
        checkpoint = batch_filename(hla, length)
        if checkpoint.exists():
            continue
        peptides = sorted({key[1] for key in keys})
        try:
            result, info = predict_batch(hla, peptides)
        except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
            result, info = None, {"error": type(exc).__name__}
        if result is None:
            errors[checkpoint.name] = info
            access_error = info.get("http_status") in {403, 429}
            consecutive_access_errors = consecutive_access_errors + 1 if access_error else 0
            print(f"Batch {index}/{len(groups)} unavailable ({info.get('http_status', info.get('error'))})", flush=True)
            if consecutive_access_errors >= 2 or info.get("http_status") == 429:
                print("Paused requests after repeated access errors.", flush=True)
                break
            time.sleep(2)
            continue
        consecutive_access_errors = 0
        compare.atomic_json(checkpoint, {
            **info, "method": "netmhcpan_el-4.1",
            "ranks": {unit_ref(key): result[key[1]] for key in keys},
        })
        print(f"Batch {index}/{len(groups)} verified ({len(keys)} ranks)", flush=True)
        time.sleep(0.55)
    if errors:
        compare.atomic_json(NEW_WORK / f"rank_errors_{time.time_ns()}.json", errors)
    _, ranks, _ = merged_ranks(values, existing)
    print(f"Verified ranks available: {len(ranks)}/{len(values)}.", flush=True)


def merged_ranks(values, existing):
    ranks = dict(existing)
    batch_hashes = {}
    for (hla, length), keys in groups_for_missing(values, existing).items():
        path = batch_filename(hla, length)
        if not path.exists():
            continue
        data = compare.load(path)
        additions = data["ranks"]
        if (data["method"] != "netmhcpan_el-4.1" or data["http_status"] != 200
                or additions.keys() != {unit_ref(key) for key in keys}
                or ranks.keys() & additions.keys()):
            raise ValueError(f"Recovery checkpoint differs from its assigned group: {path.name}")
        for value in additions.values():
            compare.number(value, 0, 100, "recovered EL rank")
        ranks.update(additions)
        batch_hashes[path.name] = compare.digest(path)
    missing = {unit_ref(key) for key in values} - ranks.keys()
    return missing, ranks, batch_hashes


def freeze():
    values, subjects = lookup_input()
    existing = prior_ranks()
    missing, ranks, batch_hashes = merged_ranks(values, existing)
    if missing:
        raise ValueError(f"Full replay cannot freeze with {len(missing)} missing EL ranks")
    by_patient = {patient: [] for patient in sorted(subjects)}
    mapping = {}
    for key, expression in sorted(values.items()):
        ref = unit_ref(key)
        mapping[ref] = key
        by_patient[key[0]].append({
            "unit_ref": ref, "el_percentile": ranks[ref], "expression": expression,
        })
    inputs = {"study_id": STUDY, "patients": [
        {"subject_ref": patient, "units": units} for patient, units in by_patient.items()
    ]}
    entries, audit = compare.nominations(PLAN, inputs, compare.models())
    if len(subjects) != 7 or any(row["patient_excluded_below_k"] for row in audit):
        raise ValueError("Full replay must include all seven patients")
    NEW_OUT.mkdir(exist_ok=False)
    compare.atomic_json(NEW_WORK / "complete_candidate_features.json", inputs)
    compare.atomic_json(NEW_WORK / "complete_ranks.json", ranks)
    compare.atomic_json(NEW_WORK / "nomination_key.json", {
        "entries": entries, "unit_mapping": mapping, "eligibility_audit": audit,
    })
    compare.atomic_json(NEW_OUT / "blinded_list.json", {
        "study_id": STUDY, "mode": "retrospective_full_replay",
        "units": [{field: row[field] for field in ("blind_id", "unit_ref")} for row in entries],
    })
    frozen = {
        "code": Path(__file__),
        "comparison": Path(compare.__file__),
        "source_outcome_decoder": Path(__file__).with_name("correct_public_neostim_calls.py"),
        "original_freeze": OUT / "freeze_receipt.json",
        "prior_ranks": WORK / "el_ranks.json",
        "complete_ranks": NEW_WORK / "complete_ranks.json",
        "features": NEW_WORK / "complete_candidate_features.json",
        "nomination_key": NEW_WORK / "nomination_key.json",
        "blinded_list": NEW_OUT / "blinded_list.json",
    }
    compare.atomic_json(NEW_OUT / "freeze_receipt.json", {
        "time_utc": utc_now(), "source_sha256": SOURCE_HASH,
        "weights_sha256": compare.WEIGHTS_HASH,
        "code_and_input_hashes": {name: compare.digest(path) for name, path in frozen.items()},
        "input_paths": {name: str(path) for name, path in frozen.items()},
        "new_rank_batch_hashes": batch_hashes, "method": "IEDB NetMHCpan 4.1 EL",
        "initial_rank_count": len(existing), "complete_rank_count": len(ranks),
        "ranked_patients": len(subjects), "budget_per_patient": PLAN["k"],
        "outcome_scope": "Retrospective. Prior four-person result was already inspected.",
    })
    print(f"Frozen complete comparison for {len(subjects)} patients and {len(ranks)} pairs.")


def evaluate():
    receipt_file = NEW_OUT / "freeze_receipt.json"
    receipt = compare.load(receipt_file)
    for name, path in receipt["input_paths"].items():
        if compare.digest(Path(path)) != receipt["code_and_input_hashes"][name]:
            raise ValueError(f"Frozen artifact changed: {name}")
    for name, expected in receipt["new_rank_batch_hashes"].items():
        if compare.digest(NEW_WORK / name) != expected:
            raise ValueError(f"Recovered batch changed: {name}")
    key = compare.load(NEW_WORK / "nomination_key.json")
    candidates = compare.load(NEW_WORK / "complete_candidate_features.json")
    new_entries, _ = compare.nominations(PLAN, candidates, compare.models())
    by_ref = {row["unit_ref"]: row for row in key["entries"]}
    for row in new_entries:
        if row["rank"] != by_ref[row["unit_ref"]]["rank"]:
            raise ValueError("Nomination replay did not reproduce")
    if len(new_entries) != len(by_ref):
        raise ValueError("Nomination replay differs in size")

    compare.atomic_json(NEW_OUT / "outcome_access.json", {
        "time_utc": utc_now(), "freeze_sha256": compare.digest(receipt_file),
        "purpose": "Start joining source outcome columns on the exact frozen patient–peptide–HLA keys.",
    })
    selected = {tuple(key["unit_mapping"][r["unit_ref"]]): r for r in key["entries"]}
    wells = defaultdict(Counter)
    categories = Counter()
    for row in sheet("Research scale"):
        nomination = selected.get(unit_key(row))
        if row[9] is not None and nomination is not None:
            wells[nomination["blind_id"]][status(row)] += 1
            categories[str(row[10])] += 1
    calls = {row["blind_id"]: {"status": collapse(wells[row["blind_id"]])} for row in key["entries"]}
    calls_file = NEW_WORK / "locked_calls.json"
    compare.atomic_json(calls_file, calls)
    patients = compare.patient_outcomes(key, calls)
    counts = {arm: Counter(calls[r["blind_id"]]["status"] for r in key["entries"]
                           if arm in r["rank"]) for arm in compare.ARMS}
    differences = []
    for patient in patients.values():
        if any(sum(patient[arm].values()) != PLAN["k"] for arm in compare.ARMS):
            raise ValueError("A patient received an unequal nomination budget")
        differences.append(patient["challenger"]["positive"] - patient["binding_only"]["positive"])
    if any(counts[arm] != sum((row[arm] for row in patients.values()), Counter()) for arm in compare.ARMS):
        raise ValueError("Paired and direct results differ")
    exact, equivalent = overlap(key)
    report = {
        "comparison": "retrospective_full_replay", "rank_coverage": [receipt["complete_rank_count"], 177],
        "patients": len(patients), "nominations_per_arm_per_patient": PLAN["k"],
        "source": "https://doi.org/10.1038/s41467-026-68680-1",
        "model_and_rules_relation": "Same frozen v04 weights, original top-ten budget, verified EL method, expression feature, candidate definitions, tie rule, and corrected study outcome decoder.",
        "arm_status_counts": counts, "shared_nominations": sum(row["shared_nominations"] for row in patients.values()),
        "union_status_counts": Counter(row["status"] for row in calls.values()),
        "extra_confirmed_hits": sum(differences), "mean_extra_confirmed_hits_per_patient": sum(differences) / len(patients),
        "patients_challenger_better_tied_worse": [sum(x > 0 for x in differences), differences.count(0), sum(x < 0 for x in differences)],
        "gain_range_with_unresolved_units": [
            sum(row["gain_low"] for row in patients.values()) / len(patients),
            sum(row["gain_high"] for row in patients.values()) / len(patients),
        ],
        "descriptive_paired_patient_bootstrap_interval_95": compare.bootstrap([patients[p] for p in sorted(patients)]),
        "nominated_exact_prior_sequence_matches": len(by_ref.keys() & exact),
        "nominated_ile_leu_equivalent_prior_matches_including_exact": len(by_ref.keys() & equivalent),
        "per_patient": patients, "source_well_call_categories": categories,
        "freeze_sha256": compare.digest(receipt_file), "locked_calls_sha256": compare.digest(calls_file),
        "scope": "Public candidate pool preselected by NEO-STIM. CD8 tetramer recognition after in vitro stimulation. Four participants and some calls were already inspected; this is a separate descriptive full-coverage replay.",
    }
    compare.atomic_json(NEW_OUT / "evaluation.json", report)
    print(f"{len(patients)} patients, {dict(counts['challenger'])} expression, "
          f"{dict(counts['binding_only'])} EL only; {sum(differences):+d} hits.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("recover", "freeze", "evaluate"))
    {"recover": recover, "freeze": freeze, "evaluate": evaluate}[parser.parse_args().phase]()
