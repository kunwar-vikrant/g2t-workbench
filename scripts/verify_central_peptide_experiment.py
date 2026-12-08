"""Independently recount saved nominations and replay the fitted ranking models."""

from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import test_central_peptide_recognition as ranker

audit = ranker.audit


def independent_nominations(rows, model, study):
    # Deliberately do not call ranker's score or top-ten implementation.
    ordered = []
    for row in rows:
        segment = row["peptide"][3:-1]
        features = (sum(ranker.KD[aa] for aa in segment) / len(segment),
                    sum(aa in {"F", "W", "Y"} for aa in segment) / len(segment))
        value = row["base_logit"] + sum(
            (x - mean) / scale * beta for x, mean, scale, beta in
            zip(features, model["mean"], model["scale"], model["coef"]))
        raw = json.dumps(["g2t-blinded-v1", study, row["patient"], row["unit_ref"]],
                         sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
        ordered.append((-value, hashlib.sha256(raw).hexdigest(), row["unit_ref"]))
    return {u for _, _, u in sorted(ordered)[:10]}


def main():
    ranker.verify()
    data = audit.cohorts()  # Re-extract outcomes from the original public assay artifacts.
    for case in data.values():
        case["rows"] = audit.scored_rows(case["rows"])
    evaluation = audit.neo.compare.load(ranker.OUT / "evaluation.json")
    lock = audit.neo.compare.load(ranker.OUT / "transfer_lock.json")
    assert evaluation["freeze_sha256"] == audit.neo.compare.digest(ranker.OUT / "freeze.json")
    assert evaluation["transfer_lock_sha256"] == audit.neo.compare.digest(ranker.OUT / "transfer_lock.json")
    assert lock["freeze_sha256"] == evaluation["freeze_sha256"]
    before = audit.neo.compare.load(audit.OUT / "evaluation_before_diagnostic_fix.json")
    after = audit.neo.compare.load(audit.OUT / "evaluation.json")
    for key in ("analyses", "nominations"):
        assert before[key] == after[key], "Diagnostic-only fix altered scientific results"
    assert audit.neo.compare.load(audit.bladder.WORK / "locked_calls.json") == data["bladder"]["calls"]
    seen = defaultdict(set)
    for entry in evaluation["nominations"]:
        key = entry["analysis"], entry["patient"]
        assert entry["unit_ref"] not in seen[key]
        seen[key].add(entry["unit_ref"])
    results, replacements = {}, []
    for analysis, aggregate in evaluation["analyses"].items():
        target = data["neostim" if analysis == "bladder_to_neostim" else "bladder"]
        calls, totals, baseline_totals = target["calls"], Counter(), Counter()
        retained_counts = []
        for detail in aggregate["per_patient"]:
            patient = detail["patient"]
            panel = [r for r in target["rows"] if r["patient"] == patient]
            training, excluded = audit.purge(data["bladder"]["rows"],
                target["rows"] if analysis == "bladder_to_neostim" else panel)
            if analysis == "bladder_to_neostim":
                assert excluded == lock["purging"]
                assert detail["model"] == lock["model"]
            else:
                assert excluded == detail["purging"]
                assert detail["model"]["C"] == detail["inner_selection"]["selected_C"]
            retained_counts.append(len(training))
            forbidden = {r["unit_ref"] for r in panel}
            class GuardedLabels(dict):
                def __getitem__(self, key):
                    assert key not in forbidden, "Held-out label accessed while refitting"
                    return super().__getitem__(key)
            fitted = ranker.fit(training, GuardedLabels(data["bladder"]["calls"]), detail["model"]["C"])
            for key in ("coef", "mean", "scale"):
                np.testing.assert_allclose(fitted[key], detail["model"][key], rtol=1e-10, atol=1e-10)
            selected = independent_nominations(panel, fitted, target["study"])
            assert len(selected) == 10
            assert selected == seen[analysis, patient]
            baseline = {r["unit_ref"] for r in audit.top(panel, target["study"], "rna", 1)}
            zero = {**fitted, "coef": [0.0, 0.0]}
            assert independent_nominations(panel, zero, target["study"]) == baseline
            selected_counts, old_counts = Counter(calls[u] for u in selected), Counter(calls[u] for u in baseline)
            assert dict(selected_counts) == detail["challenger_calls"]
            assert dict(old_counts) == detail["baseline_calls"]
            assert selected_counts["positive"] - old_counts["positive"] == detail["gain"]["confirmed"]
            totals.update(selected_counts)
            baseline_totals.update(old_counts)
            lookup = {r["unit_ref"]: r for r in panel}
            for change, units in (("added", selected - baseline), ("removed", baseline - selected)):
                for ref in sorted(units):
                    row = lookup[ref]
                    replacements.append({"analysis": analysis, "patient": patient, "change": change,
                        "unit_ref": ref, "peptide": row["peptide"], "hla": row["hla"],
                        "gene": row["gene"], "assay_call": calls[ref],
                        "el_percentile": row["el_percentile"], "measured_rna_tpm": row["measured_rna_tpm"]})
        assert dict(totals) == aggregate["challenger_calls"]
        assert dict(baseline_totals) == aggregate["baseline_calls"]
        wins, ties, losses = aggregate["patient_better_tied_worse"]
        nonzero = wins + losses
        sign_p = min(1.0, 2 * sum(math.comb(nonzero, k) for k in range(min(wins, losses) + 1)) / 2 ** nonzero) if nonzero else 1.0
        results[analysis] = {"patients": aggregate["patients"], "baseline_calls": dict(baseline_totals),
            "challenger_calls": dict(totals), "training_rows_range": [min(retained_counts), max(retained_counts)],
            "two_sided_patient_sign_p_descriptive_unadjusted": sign_p,
            "model_replays_and_nomination_recounts_passed": True}
    checks = {"frozen_dependencies_verified": True, "source_assays_reextracted": True,
        "fitted_coefficients_reproduced_without_heldout_labels": True,
        "baseline_reproduction_exact": True, "independent_nomination_replay_exact": True,
        "diagnostic_only_fix_preserved_results": True,
        "statistical_caution": "Sign tests and fixed-fold bootstrap are descriptive, unadjusted for adaptive selection and repeated experiments; not confirmatory evidence",
        "analyses": results,
        "files": {name: {"path": str(path), "sha256": audit.neo.compare.digest(path)} for name, path in {
            "verifier": Path(__file__), "behavioral_tests": audit.neo.ROOT / "tests/test_central_peptide_ranker.py",
            "evaluation": ranker.OUT / "evaluation.json"}.items()}}
    audit.save(ranker.OUT / "verification.json", checks)
    audit.save(ranker.OUT / "nomination_changes.json", replacements)
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
