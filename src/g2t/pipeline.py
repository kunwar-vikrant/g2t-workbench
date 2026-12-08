from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path
from datetime import UTC, datetime
from typing import Any

from . import __version__
from .contracts import ValidationError, known_keys, object_value
from .models import Candidate, CaseMetadata
from .optimizer import build_portfolio
from .scoring import DEFAULT_POLICY, ScoringPolicy, score_candidates
from .validation import validate_payload


def _digest(payload: dict[str, Any]) -> str:
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return f"sha256:{hashlib.sha256(canonical).hexdigest()}"


def analyze_payload(
    payload: dict[str, Any],
    *,
    max_candidates: int = 10,
    policy: ScoringPolicy = DEFAULT_POLICY,
    evidence_root: Path | None = None,
) -> dict[str, Any]:
    payload = object_value(payload, "payload")
    known_keys(payload, {"case", "candidates", "source_provenance"}, "payload")
    object_value(payload.get("source_provenance", {}), "source_provenance")
    case = CaseMetadata.from_dict(payload.get("case"))
    rows = payload.get("candidates")
    if not isinstance(rows, list) or not 1 <= len(rows) <= 10000:
        raise ValidationError("candidates must be an array of 1-10000 records")
    candidates = [Candidate.from_dict(item) for item in rows]
    validate_payload(case, candidates)

    scores = score_candidates(candidates, policy, case=case, evidence_root=evidence_root)
    portfolio = build_portfolio(scores, max_candidates=max_candidates)
    input_digest = _digest(payload)

    return {
        "status": "research_use_only",
        "disclaimer": (
            "This output is computational research support. It is not a diagnosis, prescription, "
            "manufacturing instruction, or evidence of clinical safety or efficacy."
        ),
        "case": {
            "case_id": case.case_id,
            "indication": case.indication,
            "genome_build": case.genome_build,
            "pipeline_version": case.pipeline_version,
            "data_class": case.data_class,
        },
        "summary": {
            "candidate_count": len(scores),
            "eligible_count": sum(result.eligible for result in scores),
            "selected_count": len(portfolio.selected_ids),
        },
        "portfolio": portfolio.to_dict(),
        "ranked_candidates": [result.to_dict() for result in scores],
        "provenance": {
            "workbench_version": __version__,
            "generated_at": datetime.now(UTC).isoformat(),
            "python_version": platform.python_version(),
            "input_digest": input_digest,
            "scoring_policy": policy.__dict__,
            "deterministic": True,
            "score_semantics": "uncalibrated research priority; not a response or safety probability",
            "missing_value_policy": "null retained; zero positive contribution and maximum risk penalty",
            "score_formula": "(weighted components - risk penalties + 0.40) / 1.40; fixed affine scaling",
            "evidence_verification": "local artifact digest and claim matching; scientific review still required",
            "model_fingerprint": model_fingerprint(),
            "source_provenance": payload.get("source_provenance", {}),
        },
    }


def model_fingerprint() -> str:
    digest = hashlib.sha256()
    for name in ("__init__.py", "contracts.py", "models.py", "validation.py", "evidence.py", "scoring.py", "optimizer.py", "importers.py", "pipeline.py", "benchmark.py", "evaluation.py"):
        digest.update(name.encode())
        digest.update(Path(__file__).with_name(name).read_bytes())
    return digest.hexdigest()
