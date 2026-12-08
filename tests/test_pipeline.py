from __future__ import annotations

import json
import unittest
import tempfile
from pathlib import Path

from g2t.models import Candidate, CaseMetadata
from g2t.optimizer import build_portfolio
from g2t.pipeline import analyze_payload
from g2t.scoring import score_candidate, score_candidates
from g2t.validation import ValidationError, validate_payload
from support import supported_payload


ROOT = Path(__file__).resolve().parents[1]


def demo_payload() -> dict:
    return json.loads((ROOT / "examples" / "demo_case.json").read_text(encoding="utf-8"))


class PipelineTests(unittest.TestCase):
    def test_demo_is_deterministic_except_timestamp(self) -> None:
        first = analyze_payload(demo_payload(), max_candidates=3)
        second = analyze_payload(demo_payload(), max_candidates=3)
        self.assertEqual(first["portfolio"], second["portfolio"])
        self.assertEqual(first["ranked_candidates"], second["ranked_candidates"])
        self.assertEqual(first["provenance"]["input_digest"], second["provenance"]["input_digest"])

    def test_safety_gate_blocks_high_scoring_candidate(self) -> None:
        payload = demo_payload()
        unsafe = dict(payload["candidates"][0])
        unsafe["normal_tissue_safety"] = 0.2
        result = score_candidate(Candidate.from_dict(unsafe))
        self.assertFalse(result.eligible)
        self.assertIn("normal-tissue safety below policy", result.gate_failures)

    def test_portfolio_rewards_coverage(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            result = analyze_payload(supported_payload(root), evidence_root=root, max_candidates=3)
        self.assertEqual(result["summary"]["selected_count"], 3)
        self.assertGreaterEqual(len(result["portfolio"]["hla_coverage"]), 3)
        self.assertIn("trunk", result["portfolio"]["clone_coverage"])

    def test_missing_matched_normal_is_rejected(self) -> None:
        payload = demo_payload()
        payload["case"]["matched_normal"] = False
        with self.assertRaisesRegex(ValidationError, "matched normal DNA"):
            analyze_payload(payload)

    def test_out_of_range_feature_is_rejected(self) -> None:
        payload = demo_payload()
        payload["candidates"][0]["immunogenicity"] = 1.1
        with self.assertRaisesRegex(ValidationError, "immunogenicity"):
            analyze_payload(payload)

    def test_duplicate_candidate_id_is_rejected(self) -> None:
        payload = demo_payload()
        payload["candidates"][1]["candidate_id"] = payload["candidates"][0]["candidate_id"]
        with self.assertRaisesRegex(ValidationError, "duplicate candidate_id"):
            analyze_payload(payload)


if __name__ == "__main__":
    unittest.main()
