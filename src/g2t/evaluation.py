"""Freeze predictions before joining independently supplied experimental outcomes."""
from __future__ import annotations

from collections import defaultdict
from datetime import UTC, datetime
import hashlib
import json
import random
import re
from pathlib import Path
from typing import Any

from .benchmark import _auc
from .contracts import ValidationError, object_value
from .importers import _sha256
from .models import Candidate, CaseMetadata
from .pipeline import analyze_payload, model_fingerprint
from .scoring import DEFAULT_POLICY, score_candidates
from .validation import validate_candidate


def _digest(value: Any) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def freeze_cohort(payloads: list[dict], *, development_case_ids: list[str], top_k: int = 10) -> dict:
    if type(top_k) is not int or not 1 <= top_k <= 100:
        raise ValidationError("top_k must be an integer between 1 and 100")
    if not payloads:
        raise ValidationError("at least one case is required")
    rows, digests, seen = [], {}, set()
    # The caller declares development IDs; institutional audits must check any
    # renamed patient and peptide overlap against the actual development cohorts.
    for payload in payloads:
        result = analyze_payload(payload)
        case_id = result["case"]["case_id"]
        if case_id in seen or case_id in development_case_ids:
            raise ValidationError("duplicate case or case overlaps declared development cohort")
        if case_id == "HCC1395-REFERENCE" or payload.get("source_provenance", {}).get("pinned_hcc1395_fixture"):
            raise ValidationError("HCC1395 is a development fixture; it cannot be frozen as an independent cohort")
        if result["case"]["data_class"] == "synthetic":
            raise ValidationError("synthetic cases cannot be evaluated as an experimental cohort")
        seen.add(case_id)
        digests[case_id] = result["provenance"]["input_digest"]
        for entry in result["ranked_candidates"]:
            c = entry["candidate"]
            if c["peptide"] is None:
                raise ValidationError("experimental ranking requires a peptide for every candidate")
            rows.append({"case_id": case_id, "candidate_id": c["candidate_id"], "peptide": c["peptide"],
                         "hla_alleles": c["hla_alleles"], "score": entry["score"],
                         "missing_features": entry["missing_features"],
                         "baseline_expression": c["rna_expression"],
                         "baseline_binding": max((c[n] for n in ("mhc1_binding", "mhc2_binding") if c[n] is not None), default=None),
                         "baseline_presentation": max((c[n] for n in ("mhc1_presentation", "mhc2_presentation") if c[n] is not None), default=None)})
    frozen = {"format": "g2t-frozen-cohort-0.2", "created_at": datetime.now(UTC).isoformat(),
              "model_fingerprint": model_fingerprint(), "policy": DEFAULT_POLICY.__dict__,
              "top_k_per_case": top_k, "declared_development_case_ids": sorted(set(development_case_ids)),
              "case_input_digests": digests, "predictions": rows,
              "independence": "requires external audit of patient identities, peptide overlap, timestamps, and training data"}
    return {**frozen, "freeze_digest": _digest(frozen)}


def freeze_assay_candidates(document: dict, *, development_case_ids: list[str],
                            assay_artifact: Path, top_k: int = 10) -> dict:
    """Freeze an incomplete assay panel without asserting sequencing metadata.

    This path evaluates candidate ranking only. It cannot grant review eligibility.
    """
    document = object_value(document, "assay features")
    if type(top_k) is not int or not 1 <= top_k <= 100:
        raise ValidationError("top_k must be between 1 and 100")
    for field in ("study_id", "source", "feature_mapping", "artifact_sha256"):
        if not isinstance(document.get(field), str) or not document[field].strip():
            raise ValidationError(f"assay features require {field}")
    if document["artifact_sha256"] != _sha256(assay_artifact):
        raise ValidationError("assay source artifact digest mismatch")
    records = document.get("records")
    if not isinstance(records, list) or not 1 <= len(records) <= 10000:
        raise ValidationError("assay feature records must contain 1-10000 entries")
    groups = defaultdict(list)
    for entry in records:
        entry = object_value(entry, "assay feature record")
        case_id = entry.get("case_id")
        if not isinstance(case_id, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{2,63}", case_id):
            raise ValidationError("assay features require pseudonymous case IDs")
        if case_id in development_case_ids or case_id == "HCC1395-REFERENCE":
            raise ValidationError("assay case overlaps declared development cohort")
        candidate = Candidate.from_dict(entry.get("candidate"))
        if candidate.peptide is None:
            raise ValidationError("assay candidate peptide is required")
        if not candidate.hla_alleles:
            raise ValidationError("assay candidate HLA is required")
        groups[case_id].append(candidate)
    predictions, case_digests = [], {}
    for case_id, candidates in sorted(groups.items()):
        # Only candidate validation uses this context; sample evidence remains
        # unknown. The context is never returned as a patient case or scored.
        context = CaseMetadata(case_id, "assay panel", "UNSPECIFIED", False, False, "",
                               tuple(sorted({a for c in candidates for a in c.hla_alleles})))
        ids = [c.candidate_id for c in candidates]
        if len(ids) != len(set(ids)):
            raise ValidationError("duplicate assay candidate ID within case")
        for c in candidates:
            errors = validate_candidate(c, context)
            if errors:
                raise ValidationError("; ".join(errors))
        case_digests[case_id] = _digest([entry for entry in records if entry["case_id"] == case_id])
        for entry in score_candidates(candidates):
            c = entry.candidate
            predictions.append({"case_id": case_id, "candidate_id": c.candidate_id, "peptide": c.peptide,
                                "hla_alleles": list(c.hla_alleles), "score": entry.score,
                                "missing_features": list(entry.missing_features),
                                "baseline_expression": c.rna_expression,
                                "baseline_binding": max((x for x in (c.mhc1_binding, c.mhc2_binding) if x is not None), default=None),
                                "baseline_presentation": max((x for x in (c.mhc1_presentation, c.mhc2_presentation) if x is not None), default=None)})
    frozen = {"format": "g2t-frozen-cohort-0.2", "created_at": datetime.now(UTC).isoformat(),
              "model_fingerprint": model_fingerprint(), "policy": DEFAULT_POLICY.__dict__,
              "top_k_per_case": top_k, "declared_development_case_ids": sorted(set(development_case_ids)),
              "case_input_digests": case_digests, "predictions": predictions,
              "study_id": document["study_id"], "source": document["source"],
              "source_artifact_sha256": document["artifact_sha256"], "feature_mapping": document["feature_mapping"],
              "analysis_scope": "incomplete assay feature panel; sequencing and treatment eligibility are not evaluated",
              "independence": "external retrospective dataset; training overlap and chronological independence require external audit"}
    return {**frozen, "freeze_digest": _digest(frozen)}


def _metrics(rows: list[dict], top_k: int) -> dict:
    labels, scores = [r["label"] for r in rows], [r["score"] for r in rows]
    positive_count = sum(labels)
    # Average precision evaluated at tied-score group boundaries, so candidate
    # identifiers never decide how tied predictions affect the PR metric.
    groups = defaultdict(list)
    for r in rows:
        groups[r["score"]].append(r["label"])
    cumulative, seen, average_precision = 0, 0, 0.0
    for score in sorted(groups, reverse=True):
        group = groups[score]
        cumulative += sum(group)
        seen += len(group)
        if positive_count:
            average_precision += (sum(group) / positive_count) * cumulative / seen
    by_case = defaultdict(list)
    for r in rows:
        by_case[r["case_id"]].append(r)
    per_case = {}
    for case_id, case_rows in sorted(by_case.items()):
        ranked = sorted(case_rows, key=lambda r: (-r["score"], r["candidate_id"]))
        count = min(top_k, len(ranked))
        hits = sum(r["label"] for r in ranked[:count])
        positives = sum(r["label"] for r in ranked)
        per_case[case_id] = {"candidates": len(ranked), "positive_count": positives, "top_k": count,
                             "hits": hits, "precision": hits / count,
                             "recall": hits / positives if positives else None}
    recalls = [r["recall"] for r in per_case.values() if r["recall"] is not None]
    return {"candidate_count": len(rows), "case_count": len(by_case), "positive_count": positive_count,
            "positive_prevalence": positive_count / len(rows), "auroc": _auc(labels, scores),
            "average_precision": average_precision if positive_count else None,
            "macro_precision_at_k": sum(r["precision"] for r in per_case.values()) / len(per_case),
            "macro_recall_at_k": sum(recalls) / len(recalls) if recalls else None, "per_case": per_case}


def evaluate_outcomes(frozen: dict, outcomes: dict, *, bootstrap_replicates: int = 500,
                      assay_artifact: Path | None = None) -> dict:
    frozen = object_value(frozen, "frozen cohort")
    content = {k: v for k, v in frozen.items() if k != "freeze_digest"}
    if frozen.get("freeze_digest") != _digest(content):
        raise ValidationError("frozen prediction digest mismatch")
    if frozen.get("model_fingerprint") != model_fingerprint() or frozen.get("policy") != DEFAULT_POLICY.__dict__:
        raise ValidationError("model or policy changed since predictions were frozen; use the recorded version")
    outcomes = object_value(outcomes, "outcomes")
    if outcomes.get("endpoint") not in {"t_cell_response", "peptide_presentation"}:
        raise ValidationError("endpoint must be t_cell_response or peptide_presentation")
    for name in ("dataset_id", "source", "assay_method", "artifact_sha256"):
        if not isinstance(outcomes.get(name), str) or not outcomes[name].strip():
            raise ValidationError(f"outcomes.{name} is required")
    if len(outcomes["artifact_sha256"]) != 64 or any(c not in "0123456789abcdef" for c in outcomes["artifact_sha256"]):
        raise ValidationError("outcomes artifact_sha256 must be a lowercase digest")
    if assay_artifact is not None and outcomes["artifact_sha256"] != _sha256(assay_artifact):
        raise ValidationError("outcomes source artifact digest mismatch")
    if frozen.get("source_artifact_sha256") and frozen["source_artifact_sha256"] != outcomes["artifact_sha256"]:
        raise ValidationError("feature and outcome source artifacts differ")
    records = outcomes.get("records")
    if not isinstance(records, list) or not records:
        raise ValidationError("outcomes.records must be a nonempty array")
    joined = {}
    for r in records:
        r = object_value(r, "outcome")
        if type(r.get("label")) is not bool:
            raise ValidationError("outcome label must be a JSON boolean")
        if not all(isinstance(r.get(k), str) and r[k] for k in ("case_id", "candidate_id", "peptide")):
            raise ValidationError("every outcome requires case_id, candidate_id, and peptide")
        key = (r["case_id"], r["candidate_id"])
        if key in joined:
            raise ValidationError("duplicate outcome key")
        joined[key] = r
    keys = {(r["case_id"], r["candidate_id"]) for r in frozen["predictions"]}
    if len(keys) != len(frozen["predictions"]) or keys != set(joined):
        raise ValidationError("outcomes must match every frozen candidate exactly; no silent exclusions")
    rows = []
    for prediction in frozen["predictions"]:
        outcome = joined[(prediction["case_id"], prediction["candidate_id"])]
        if prediction["peptide"] != outcome["peptide"]:
            raise ValidationError("outcome peptide differs from frozen prediction")
        rows.append({**prediction, "label": outcome["label"]})
    top_k = frozen["top_k_per_case"]
    result = _metrics(rows, top_k)
    cases = sorted({r["case_id"] for r in rows})
    intervals = {}
    if type(bootstrap_replicates) is not int or not 0 <= bootstrap_replicates <= 2000:
        raise ValidationError("bootstrap_replicates must be between 0 and 2000")
    if len(cases) >= 2 and bootstrap_replicates:
        rng = random.Random(20261016)
        by_case = {case: [r for r in rows if r["case_id"] == case] for case in cases}
        distributions = defaultdict(list)
        for _ in range(bootstrap_replicates):
            sample = []
            for index, case in enumerate(rng.choices(cases, k=len(cases))):
                sample.extend({**r, "case_id": f"bootstrap-{index}"} for r in by_case[case])
            stats = _metrics(sample, top_k)
            for name in ("auroc", "average_precision", "macro_recall_at_k", "macro_precision_at_k"):
                if stats[name] is not None:
                    distributions[name].append(stats[name])
        for name, values in distributions.items():
            values.sort()
            intervals[name] = {"lower": values[int((len(values)-1)*0.025)], "upper": values[int((len(values)-1)*0.975)],
                               "valid_replicates": len(values)}
    baselines = {}
    for feature in ("baseline_expression", "baseline_binding", "baseline_presentation"):
        available = [r for r in rows if r[feature] is not None]
        baselines[feature] = {"coverage": len(available) / len(rows),
                              "metrics": _metrics([{**r, "score": r[feature]} for r in rows], top_k)
                              if len(available) == len(rows) else None}
    hla_groups = defaultdict(list)
    for r in rows:
        for allele in r["hla_alleles"]:
            hla_groups[allele].append(r)
    return {"format": "g2t-experimental-evaluation-0.2", "dataset_id": outcomes["dataset_id"],
            "endpoint": outcomes["endpoint"], "freeze_digest": frozen["freeze_digest"],
            "model_fingerprint": frozen["model_fingerprint"], "outcomes_digest": _digest(outcomes),
            "source_artifact_verified": assay_artifact is not None,
            "analysis_scope": frozen.get("analysis_scope", "case feature ranking"),
            "metrics": result, "patient_cluster_bootstrap_95_intervals": intervals,
            "bootstrap_replicates": bootstrap_replicates, "baselines": baselines,
            "hla_subgroups": {allele: _metrics(group, top_k) for allele, group in sorted(hla_groups.items())},
            "calibration": "not assessed; research score is not a probability",
            "clinical_readiness": "not established",
            "limitations": ["Independence and chronological locking require external audit; hashes are integrity checks.",
                            "Assay-negative is specific to the recorded experiment, not proof of universal non-immunogenicity.",
                            "HLA subgroups can overlap; small cohorts have unstable confidence intervals.",
                            "Evaluation requires complete outcome matching and does not infer untested labels."]}
