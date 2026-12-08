"""Verify feature provenance against operator-provided, content-addressed JSON artifacts.

Digest verification establishes content integrity and subject/value matching. It
does not establish the scientific validity of a method or a reviewer's authority.
Only the operator chooses the evidence directory; payloads never choose paths.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .models import Evidence
from .contracts import load_json


CASE_EVIDENCE = ("matched_normal", "tumor_rna", "genome_build", "hla_alleles", "consent_code")
MAX_ARTIFACT_BYTES = 1024 * 1024


def verify_record(record: Evidence | None, *, feature: str, value: Any,
                  case_id: str, candidate_id: str | None, root: Path | None,
                  cache: dict | None = None) -> str | None:
    if record is None:
        return "evidence record absent"
    if record.kind == "synthetic":
        return "synthetic evidence cannot support research eligibility"
    if feature in {"normal_tissue_safety", "self_similarity_risk"} and record.kind not in {"measurement", "review"}:
        return "safety evidence requires a measurement or documented review"
    if feature == "uncertainty" and not record.calibration_id:
        return "uncertainty calibration reference absent"
    if root is None:
        return "artifact directory not configured"
    canonical = lambda item: json.dumps(item, sort_keys=True, separators=(",", ":"), allow_nan=False)
    expected = {"case_id": case_id, "candidate_id": candidate_id, "feature": feature,
                "value": value, "kind": record.kind, "source": record.source,
                "method": record.method, "version": record.version,
                "calibration_id": record.calibration_id}
    if cache is not None and record.artifact_sha256 in cache:
        claims = cache[record.artifact_sha256]
        return None if canonical(expected) in claims else "no matching subject, feature, value, and method claim in artifact"
    if cache is not None and len(cache) >= 64:
        return "per-analysis artifact budget exceeded"
    try:
        base = root.resolve(strict=True)
        path = base / f"{record.artifact_sha256}.json"
        if path.is_symlink() or path.resolve(strict=True).parent != base:
            return "artifact must be a regular file inside the configured directory"
        if not path.is_file() or path.stat().st_size > MAX_ARTIFACT_BYTES:
            return "artifact missing or exceeds size limit"
        content = path.read_bytes()
        if len(content) > MAX_ARTIFACT_BYTES or hashlib.sha256(content).hexdigest() != record.artifact_sha256:
            return "artifact digest mismatch"
        document = load_json(content)
    except (OSError, ValueError, RuntimeError):
        return "artifact unreadable or invalid JSON"
    if not isinstance(document, dict) or not isinstance(document.get("claims"), list):
        return "artifact must contain a claims array"
    # JSON canonicalization also distinguishes true from 1, unlike Python equality.
    claims = set()
    for claim in document["claims"]:
        if not isinstance(claim, dict):
            continue
        actual = {key: claim.get(key, "" if key == "calibration_id" else None) for key in expected}
        try:
            claims.add(canonical(actual))
        except (TypeError, ValueError):
            continue
    if cache is not None:
        cache[record.artifact_sha256] = claims
    return None if canonical(expected) in claims else "no matching subject, feature, value, and method claim in artifact"
