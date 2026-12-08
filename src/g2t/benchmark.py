from __future__ import annotations

from collections import Counter
from typing import Any

from .models import Candidate, CaseMetadata
from .scoring import score_candidates
from .validation import ValidationError, validate_payload


def _auc(labels: list[bool], scores: list[float]) -> float | None:
    if len(labels) != len(scores):
        raise ValidationError("label and score counts differ")
    positive_count, negative_count = sum(labels), len(labels) - sum(labels)
    if not positive_count or not negative_count:
        return None
    groups = {}
    for label, score in zip(labels, scores):
        group = groups.setdefault(score, [0, 0])
        group[int(label)] += 1
    wins, negatives_below = 0.0, 0
    for score in sorted(groups):
        negative, positive = groups[score]
        wins += positive * (negatives_below + 0.5 * negative)
        negatives_below += negative
    return round(wins / (positive_count * negative_count), 6)


def benchmark_pvac_reference(payload: dict[str, Any]) -> dict[str, Any]:
    case = CaseMetadata.from_dict(payload["case"])
    candidates = [Candidate.from_dict(item) for item in payload["candidates"]]
    validate_payload(case, candidates)
    if any(not c.annotations.get("external_reference_tier") for c in candidates):
        raise ValidationError("pVAC reference benchmark requires a Tier label for every candidate")
    ranked = sorted(score_candidates(candidates, case=case), key=lambda r: (-r.score, r.candidate.candidate_id))
    labels = [result.candidate.annotations.get("external_reference_tier") == "Pass" for result in ranked]
    values = [result.score for result in ranked]
    pass_count = sum(labels)
    top_k = pass_count
    top_labels = labels[:top_k]
    tiers = Counter(result.candidate.annotations.get("external_reference_tier", "Unknown") for result in ranked)
    selected = [result.candidate.candidate_id for result in ranked[:top_k]]
    reference = [result.candidate.candidate_id for result, label in zip(ranked, labels) if label]
    overlap = sorted(set(selected) & set(reference))

    safety_blocked = sum(
        {"normal_tissue_safety", "uncertainty"}.issubset(result.missing_features)
        for result in ranked
    )
    return {
        "dataset": payload["case"]["case_id"],
        "evaluation_role": "development reference concordance; adapter revised after inspecting HCC1395",
        "independent_validation": False,
        "candidate_count": len(ranked),
        "reference_pass_count": pass_count,
        "reference_tier_counts": dict(sorted(tiers.items())),
        "ranking_without_reference_label": {
            "auroc_pass_vs_other": _auc(labels, values),
            "precision_at_reference_pass_count": round(sum(top_labels) / top_k, 6) if top_k else None,
            "recall_at_reference_pass_count": round(sum(top_labels) / pass_count, 6) if pass_count else None,
            "top_k": top_k,
            "overlap_count": len(overlap),
            "overlap_ids": overlap,
        },
        "safety_behavior": {
            "eligible_count": sum(result.eligible for result in ranked),
            "with_missing_safety_and_uncertainty": safety_blocked,
            "expected_blocked_count": len(ranked),
            "passed": safety_blocked == len(ranked) and not any(result.eligible for result in ranked),
            "scope": "missing evidence blocks this fixture; unsafe biological target detection is unmeasured",
        },
        "interpretation": [
            "Tier and passing-peptide counts are retained for audit only and excluded from score features.",
            "AUROC and precision measure agreement with pVACtools heuristic tiers, not clinical validity.",
            "All candidates are expected to remain ineligible because normal-tissue safety and calibrated uncertainty evidence are absent.",
            "The HCC1395 dataset was inspected during development and is not an independent test cohort.",
        ],
    }
