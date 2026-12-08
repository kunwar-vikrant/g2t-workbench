"""Artificial evidence artifacts used only to test provenance mechanics."""
import hashlib
import json
from pathlib import Path

from g2t.evidence import CASE_EVIDENCE
from g2t.models import NUMERIC_FIELDS


def demo_payload():
    return json.loads((Path(__file__).resolve().parents[1] / "examples/demo_case.json").read_text())


def supported_payload(root: Path):
    payload = demo_payload()
    payload["case"]["data_class"] = "research"
    payload["case"]["case_id"] = "UNIT-TEST-ONLY"
    claims, records = [], []
    for candidate in payload["candidates"]:
        candidate["peptide"] = "ACDEFGHIK"
        candidate["annotations"] = {"source": "artificial unit-test fixture"}
    subjects = [(payload["case"], CASE_EVIDENCE, None)] + [
        (c, NUMERIC_FIELDS + ("peptide",), c["candidate_id"]) for c in payload["candidates"]]
    for subject, features, candidate_id in subjects:
        subject["evidence"] = {}
        for feature in features:
            record = {"kind": "review", "source": "artificial unit-test fixture", "method": "test-method", "version": "test-1",
                      "calibration_id": "test-only-calibration" if feature == "uncertainty" else ""}
            claims.append({**record, "case_id": payload["case"]["case_id"], "candidate_id": candidate_id,
                           "feature": feature, "value": subject[feature]})
            subject["evidence"][feature] = record
            records.append(record)
    content = json.dumps({"claims": claims}, sort_keys=True, allow_nan=False).encode()
    digest = hashlib.sha256(content).hexdigest()
    (root / f"{digest}.json").write_bytes(content)
    for record in records:
        record["artifact_sha256"] = digest
    return payload
