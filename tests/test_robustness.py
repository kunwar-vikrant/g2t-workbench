from __future__ import annotations

import copy
import json
from pathlib import Path
import tempfile
import unittest

from g2t.contracts import ValidationError, load_json
from g2t.pipeline import analyze_payload
from support import demo_payload, supported_payload


class RobustnessTests(unittest.TestCase):
    def test_rejects_coerced_boolean_flags(self):
        for field in ("matched_normal", "tumor_rna"):
            for value in ("false", "true", 1, 0, None, [], {}):
                with self.subTest(field=field, value=value):
                    payload = demo_payload()
                    payload["case"][field] = value
                    with self.assertRaises(ValidationError):
                        analyze_payload(payload)

    def test_rejects_non_numeric_and_nonfinite_features(self):
        for value in (True, False, "0.9", float("nan"), float("inf"), -0.1, 1.1, 10**500, [], {}):
            with self.subTest(value=value):
                payload = demo_payload()
                payload["candidates"][0]["uncertainty"] = value
                with self.assertRaises(ValidationError):
                    analyze_payload(payload)

    def test_duplicate_and_nonfinite_json_are_rejected(self):
        for value in ('{"case":1,"case":2}', '{"x":NaN}', '{"x":Infinity}'):
            with self.subTest(value=value), self.assertRaises(ValidationError):
                load_json(value)

    def test_rejects_wrong_structure_unknown_fields_and_hla_duplicates(self):
        cases = [[], None, {}, {"case": []}, {"case": demo_payload()["case"], "candidates": {}}]
        payload = demo_payload()
        payload["case"]["hla_alleles"].append(payload["case"]["hla_alleles"][0])
        cases.append(payload)
        payload = demo_payload()
        payload["case"]["patient_name"] = "invalid field"
        cases.append(payload)
        for payload in cases:
            with self.subTest(payload=payload), self.assertRaises(ValidationError):
                analyze_payload(payload)

    def test_synthetic_demo_never_becomes_eligible(self):
        result = analyze_payload(demo_payload())
        self.assertEqual(result["summary"]["eligible_count"], 0)
        self.assertTrue(all("synthetic case: demonstration only" in r["gate_failures"] for r in result["ranked_candidates"]))

    def test_absent_and_invalid_peptide(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            payload = supported_payload(root)
            payload["candidates"][0]["peptide"] = None
            result = analyze_payload(payload, evidence_root=root)
            entry = next(r for r in result["ranked_candidates"] if r["candidate"]["candidate_id"] == "SYN-NEO-001")
            self.assertFalse(entry["eligible"])
            self.assertIn("peptide sequence absent", entry["gate_failures"])
            payload["candidates"][0]["peptide"] = "INVALIDX"
            with self.assertRaisesRegex(ValidationError, "canonical amino acids"):
                analyze_payload(payload, evidence_root=root)

    def test_null_remains_null_and_cannot_improve_score(self):
        payload = demo_payload()
        first = analyze_payload(payload)
        payload["candidates"][0]["normal_tissue_safety"] = None
        payload["candidates"][0]["uncertainty"] = None
        second = analyze_payload(payload)
        entry = next(r for r in second["ranked_candidates"] if r["candidate"]["candidate_id"] == "SYN-NEO-001")
        original = next(r for r in first["ranked_candidates"] if r["candidate"]["candidate_id"] == "SYN-NEO-001")
        self.assertIsNone(entry["candidate"]["normal_tissue_safety"])
        self.assertIn("uncertainty", entry["missing_features"])
        self.assertLessEqual(entry["score"], original["score"])
        self.assertFalse(entry["eligible"])

    def test_claims_must_match_subject_value_and_digest(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            payload = supported_payload(root)
            result = analyze_payload(payload, evidence_root=root)
            self.assertGreater(result["summary"]["eligible_count"], 0)
            self.assertEqual(result["ranked_candidates"][0]["evidence_coverage"], 1)
            modified = copy.deepcopy(payload)
            modified["candidates"][0]["normal_tissue_safety"] = 0.99
            altered = analyze_payload(modified, evidence_root=root)
            entry = next(r for r in altered["ranked_candidates"] if r["candidate"]["candidate_id"] == "SYN-NEO-001")
            self.assertFalse(entry["eligible"])
            self.assertTrue(any("no matching subject" in message for message in entry["gate_failures"]))
            modified = copy.deepcopy(payload)
            modified["case"]["case_id"] = "OTHER-SUBJECT"
            self.assertEqual(analyze_payload(modified, evidence_root=root)["summary"]["eligible_count"], 0)
            next(root.glob("*.json")).write_text("{}")
            self.assertEqual(analyze_payload(payload, evidence_root=root)["summary"]["eligible_count"], 0)

    def test_missing_directory_and_synthetic_evidence_block(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            payload = supported_payload(root)
            self.assertEqual(analyze_payload(payload)["summary"]["eligible_count"], 0)
            for c in payload["candidates"]:
                for record in c["evidence"].values():
                    record["kind"] = "synthetic"
            self.assertEqual(analyze_payload(payload, evidence_root=root)["summary"]["eligible_count"], 0)

    def test_uncalibrated_uncertainty_and_prediction_only_safety_block(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            payload = supported_payload(root)
            for c in payload["candidates"]:
                c["evidence"]["uncertainty"]["calibration_id"] = ""
                c["evidence"]["normal_tissue_safety"]["kind"] = "prediction"
            result = analyze_payload(payload, evidence_root=root)
            self.assertEqual(result["summary"]["eligible_count"], 0)
            messages = result["ranked_candidates"][0]["gate_failures"]
            self.assertTrue(any("calibration reference absent" in m for m in messages))
            self.assertTrue(any("measurement or documented review" in m for m in messages))

    def test_declared_missing_evidence_overrides_favorable_numbers(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            payload = supported_payload(root)
            for c in payload["candidates"]:
                c["annotations"]["missing_features"] = ["normal_tissue_expression"]
            self.assertEqual(analyze_payload(payload, evidence_root=root)["summary"]["eligible_count"], 0)

    def test_candidate_order_does_not_change_results(self):
        payload = demo_payload()
        first = analyze_payload(payload)
        payload["candidates"].reverse()
        second = analyze_payload(payload)
        self.assertEqual(first["ranked_candidates"], second["ranked_candidates"])
