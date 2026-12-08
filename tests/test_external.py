from __future__ import annotations

import copy
import importlib.util
import json
from pathlib import Path
from unittest.mock import patch
import unittest

from g2t.contracts import ValidationError
from g2t.research.registry import digest
from test_research import RegistryFixture, dataset


@unittest.skipUnless(importlib.util.find_spec("sklearn"), "optional research dependencies not installed")
class ExternalTests(RegistryFixture):
    def setUp(self):
        super().setUp()
        from g2t.research.modeling import lock_plan, train_model
        self.training = dataset()
        original_test = dataset("synthetic-original-test", "sealed_test", n=4)
        self.register(self.training)
        self.register(original_test, "sealed_test")
        lock_plan(self.registry, self.training["dataset_id"], original_test["dataset_id"], "original-plan")
        self.model = train_model(self.registry, "original-plan", "saved-model")
        self.target = dataset("synthetic-external-test", "sealed_test", n=4)
        self.target["study_id"] = "Synthetic external study"
        self.target["subject_namespace"] = "external-fixture"
        self.protocol = {"purpose": "software_rehearsal", "feature_equivalence": {
            name: "Synthetic source-compatible units for software testing only" for name in self.model["feature_names"]
            if name not in {"sequence_length", "hydrophobic_fraction"}},
            "assay_equivalence": "Synthetic software fixture, not an assay", "identity_review": "Synthetic distinct identities only",
            "aliases": {}, "top_k": 2, "missing_outcomes": "screened_only", "max_missing_fraction": 0.25,
            "bootstrap_replicates": 20, "seed": 20}

    def ready(self):
        from g2t.external.runner import lock, freeze
        self.register(self.target, "sealed_test")
        plan = lock(self.registry, "saved-model", self.target["dataset_id"], "external-plan", self.protocol)
        frozen = freeze(self.registry, "external-plan", "external-run")
        return plan, frozen

    def outcomes(self, unknown=False):
        records = [{k: row[k] for k in ("record_id", "subject_id", "peptide", "hla_allele", "assay_context")} |
                   {"label": None if unknown and i % 4 == 0 else i % 4 == 3} for i, row in enumerate(self.target["records"])]
        return {k: self.target[k] for k in ("dataset_id", "unit", "endpoint", "assay_method")} | {"records": records}

    def write_outcomes(self, document=None):
        path = self.root / "outcomes.json"
        path.write_text(json.dumps(self.outcomes(True) if document is None else document))
        return path

    def test_complete_fixed_model_lifecycle_no_fit_and_unknowns_stay_unknown(self):
        from g2t.external.runner import evaluate
        from g2t.research.modeling import probabilities
        original_digest = digest(self.registry.get_object("saved-model"))
        with patch("sklearn.linear_model.LogisticRegression.fit", side_effect=AssertionError("inference must not fit")):
            _, frozen = self.ready()
            expected = probabilities(self.registry.dataset(self.target["dataset_id"])[0]["records"], self.model)
            self.assertEqual(expected, [r["probability"] for r in frozen["predictions"]])
            report = evaluate(self.registry, "external-run", self.write_outcomes())
        self.assertEqual(original_digest, digest(self.registry.get_object("saved-model")))
        self.assertEqual(report["assayed_count"], 12)
        self.assertEqual(report["unknown_count"], 4)
        self.assertEqual(report["metrics_assayed_only"]["positive_count"], 4)
        self.assertEqual(report["purpose"], "software_rehearsal")
        self.assertFalse(report["external_validation_established"])
        self.assertTrue(self.registry.verify()["verified"])

    def test_overlap_blocks_without_dropping_rows(self):
        from g2t.external.runner import audit, lock
        self.target["records"][0]["peptide"] = self.training["records"][0]["peptide"]
        self.register(self.target, "sealed_test")
        report = audit(self.registry, "saved-model", self.target["dataset_id"], self.protocol)
        self.assertFalse(report["ready_to_lock"])
        with self.assertRaises(ValidationError):
            lock(self.registry, "saved-model", self.target["dataset_id"], "bad-plan", self.protocol)
        self.assertEqual(len(self.registry.dataset(self.target["dataset_id"])[0]["records"]), 16)

    def test_aliases_detect_renamed_patient(self):
        from g2t.external.runner import audit
        self.protocol["aliases"] = {"external-fixture:" + self.target["records"][0]["subject_id"]:
                                    "synthetic:" + self.training["records"][0]["subject_id"]}
        self.register(self.target, "sealed_test")
        self.assertFalse(audit(self.registry, "saved-model", self.target["dataset_id"], self.protocol)["ready_to_lock"])

    def test_units_and_missing_features_fail(self):
        from g2t.external.runner import audit
        for row in self.target["records"]:
            row["features"]["expression_decile"] = None
        self.register(self.target, "sealed_test")
        report = audit(self.registry, "saved-model", self.target["dataset_id"], self.protocol)
        self.assertIn("excess missing model feature: expression_decile", report["blockers"])

    def test_incompatible_endpoint_rejected(self):
        from g2t.external.runner import audit
        self.target["endpoint"] = "peptide_presentation"
        self.register(self.target, "sealed_test")
        with self.assertRaises(ValidationError):
            audit(self.registry, "saved-model", self.target["dataset_id"], self.protocol)

    def test_protocol_rejects_coercion_chains_and_missing_method_declarations(self):
        from g2t.external.runner import validate_protocol
        for field, value in (("top_k", True), ("seed", "20"), ("max_missing_fraction", float("nan")),
                             ("aliases", {"a:b": "c:d", "c:d": "a:b"}), ("feature_equivalence", {})):
            changed = copy.deepcopy(self.protocol)
            changed[field] = value
            with self.subTest(field=field), self.assertRaises(ValidationError):
                validate_protocol(changed, self.model["feature_names"])

    def test_reveal_without_freeze_never_opens_outcomes(self):
        from g2t.external.runner import evaluate
        with patch("g2t.external.runner.file_digest", side_effect=AssertionError("must not open outcomes")):
            with self.assertRaises(ValidationError):
                evaluate(self.registry, "unknown-run", Path("never-opened"))

    def test_failed_identity_join_burns_blind_status_and_records_failure(self):
        from g2t.external.runner import evaluate
        self.ready()
        outcomes = self.outcomes()
        outcomes["records"][0]["assay_context"] = "different mutation"
        path = self.write_outcomes(outcomes)
        with self.assertRaises(ValidationError):
            evaluate(self.registry, "external-run", path)
        failure = self.registry.get_object("external-run-failure", "external_failure")
        self.assertTrue(failure["cohort_now_inspected"])
        from g2t.research.registry import file_digest
        def deny_outcome_access(candidate):
            if candidate == path:
                raise AssertionError("no second outcome access")
            return file_digest(candidate)
        with patch("g2t.external.runner.file_digest", side_effect=deny_outcome_access):
            with self.assertRaises(ValidationError):
                evaluate(self.registry, "external-run", path)
        self.assertTrue(self.registry.verify()["verified"])

    def test_invalid_json_is_also_recorded_as_inspected(self):
        from g2t.external.runner import evaluate
        self.ready()
        path = self.root / "invalid.json"
        path.write_text('{"duplicate":1,"duplicate":2}')
        with self.assertRaises(ValidationError):
            evaluate(self.registry, "external-run", path)
        self.assertEqual(self.registry.summary(self.target["dataset_id"])["current_status"], "inspected_after_reveal")

    def test_forbid_unknowns_is_prelocked(self):
        from g2t.external.runner import evaluate
        self.protocol["missing_outcomes"] = "forbid"
        self.ready()
        with self.assertRaises(ValidationError):
            evaluate(self.registry, "external-run", self.write_outcomes())

    def test_all_unknowns_report_no_assessable_metrics(self):
        from g2t.external.runner import evaluate
        self.ready()
        outcomes = self.outcomes()
        for row in outcomes["records"]:
            row["label"] = None
        report = evaluate(self.registry, "external-run", self.write_outcomes(outcomes))
        self.assertIsNone(report["metrics_assayed_only"])
        self.assertEqual(report["full_cohort_top_k"]["precision_bounds"], [0, 1])
        self.assertFalse(report["patient_cluster_bootstrap"]["available"])

    def test_no_protocol_replacement_or_postlock_code_changes(self):
        from g2t.external.runner import lock, freeze
        self.ready()
        with self.assertRaises(ValidationError):
            lock(self.registry, "saved-model", self.target["dataset_id"], "other-plan", self.protocol)
        with patch("g2t.external.runner.fingerprint", return_value="changed"), self.assertRaises(ValidationError):
            freeze(self.registry, "external-plan", "another-run")

    def test_outcome_artifact_tamper_detected_and_html_escaped(self):
        from g2t.external.runner import evaluate, verify_report_artifact
        from g2t.external.report import render_html
        self.ready()
        report = evaluate(self.registry, "external-run", self.write_outcomes())
        report["warnings"].append("<script>not executable</script>")
        rendered = render_html(report)
        self.assertIn("SYNTHETIC SOFTWARE REHEARSAL", rendered)
        self.assertNotIn("<script>", rendered)
        path = self.registry.root / "sources" / report["outcome_artifact_sha256"]
        path.write_text("tampered")
        with self.assertRaises(ValidationError):
            verify_report_artifact(self.registry, report)

    def test_legacy_model_fingerprint_remains_unchanged(self):
        from g2t.research.modeling import fingerprint
        self.assertEqual(self.model["code_fingerprint"], fingerprint())


if __name__ == "__main__":
    unittest.main()
