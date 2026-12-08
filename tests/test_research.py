from __future__ import annotations

import copy
import hashlib
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from g2t.contracts import ValidationError
from g2t.research.registry import FEATURES, Registry, canonical, digest, normalize_dataset
from g2t.research.overlap import SequenceIndex, audit_overlap, deduplicate, purge_training, rows_with_context


def dataset(name="synthetic-training", role="development", n=20):
    letters = "ACDEFGHIKLMNPQRSTVWY"
    rows = []
    for patient in range(n):
        for candidate in range(4):
            # Markedly distinct sequences; unambiguously synthetic fixtures.
            seq = "".join(letters[hashlib.sha256(f"{name}:{patient}:{candidate}:{i}".encode()).digest()[0] % 20] for i in range(25))
            features = dict.fromkeys(FEATURES)
            features.update(expression_decile=float(2 + candidate * 2), rna_variant_present=1.0)
            rows.append({"record_id": f"row-{patient:03d}-{candidate}", "subject_id": f"person-{name}-{patient}",
                         "peptide": seq, "hla_allele": None, "assay_context": "synthetic-test-only",
                         "source_row": str(len(rows)+1), "features": features,
                         "label": None if role == "sealed_test" else candidate == 3})
    return {"dataset_id": name, "study_id": "synthetic-tests", "subject_namespace": "synthetic",
            "unit": "mutation_window", "endpoint": "t_cell_response", "assay_method": "synthetic-test-only",
            "label_definition": "synthetic-test-only", "source": {"url": "https://example.invalid/test", "sha256": hashlib.sha256(name.encode()).hexdigest(), "license": "test fixture", "version": "1"},
            "feature_methods": dict.fromkeys(FEATURES, "synthetic-test-only"),
            "upstream_predictor": {"name": "none", "version": "none", "training_overlap": "synthetic-test-only"}, "records": rows}


class RegistryFixture(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.registry = Registry(self.root / "registry")

    def tearDown(self):
        self.registry.close()
        self.temp.cleanup()

    def register(self, doc, role="development"):
        raw = self.root / doc["dataset_id"]
        raw.write_bytes(doc["dataset_id"].encode())
        return self.registry.register(doc, raw_artifact=raw, role=role)


class RegistryTests(RegistryFixture):
    def test_immutable_id_source_and_role(self):
        doc = dataset()
        self.register(doc)
        self.register(doc)  # Idempotent exact reimport.
        changed = copy.deepcopy(doc)
        changed["records"][0]["features"]["expression_decile"] = 9
        with self.assertRaises(ValidationError):
            self.register(changed)
        with self.assertRaises(ValidationError):
            self.register(doc, "inspected_evaluation")
        self.assertTrue(self.registry.verify()["verified"])

    def test_sealed_labels_and_strict_values(self):
        doc = dataset()
        with self.assertRaises(ValidationError):
            normalize_dataset(doc, "sealed_test")
        for bad in (True, "1", float("nan"), -1, 11, 10 ** 1000):
            changed = copy.deepcopy(doc)
            changed["records"][0]["features"]["expression_decile"] = bad
            with self.subTest(bad=repr(bad)[:30]), self.assertRaises(ValidationError):
                normalize_dataset(changed, "development")

    def test_source_checksum_and_snapshot_tamper(self):
        doc = dataset()
        wrong = self.root / "wrong"
        wrong.write_text("wrong")
        with self.assertRaises(ValidationError):
            self.registry.register(doc, raw_artifact=wrong, role="development")
        self.register(doc)
        (self.registry.root / "sources" / doc["source"]["sha256"]).write_text("changed")
        with self.assertRaises(ValidationError):
            self.registry.verify()

    def test_recomputed_object_checksum_does_not_bypass_event(self):
        self.registry.put_object("plan-test", "plan", {"value": 1})
        changed = {"value": 2}
        self.registry.db.execute("UPDATE objects SET document=?,document_digest=?", (canonical(changed), digest(changed)))
        self.registry.db.commit()
        with self.assertRaises(ValidationError):
            self.registry.verify()

    def test_event_and_role_tamper_detected(self):
        self.register(dataset())
        self.registry.db.execute("UPDATE datasets SET role='sealed_test'")
        self.registry.db.commit()
        with self.assertRaises(ValidationError):
            self.registry.verify()

    def test_overlap_and_training_purge(self):
        a, b = dataset(), dataset("synthetic-test", "sealed_test")
        b["records"][0]["peptide"] = a["records"][0]["peptide"]
        b["records"][1]["subject_id"] = a["records"][1]["subject_id"]
        report = audit_overlap(a, b)
        self.assertGreater(report["counts"]["exact_right_records"], 0)
        retained, purge = purge_training(rows_with_context(a), rows_with_context(b))
        self.assertGreaterEqual(purge["excluded_records"], 4)
        self.assertEqual(len(a["records"]), len(retained) + purge["excluded_records"])
        self.assertTrue(all(r["peptide"] != b["records"][0]["peptide"] for r in retained))

    def test_near_sequences_and_il_and_indels(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY"
        index = SequenceIndex([{"peptide": sequence}])
        self.assertEqual(index.matches(sequence)["exact"], {0})
        self.assertEqual(index.matches("W" + sequence[1:])["single_substitution"], {0})
        self.assertEqual(index.matches(sequence[:-1])["single_indel"], {0})
        self.assertEqual(index.matches(sequence + "A")["single_indel"], {0})
        self.assertEqual(index.matches(sequence.replace("I", "L"))["il_equivalent"], {0})
        self.assertFalse(any(index.matches("YYYYYYYYYYYY").values()))

    def test_aliases_and_duplicate_conflicts(self):
        a, b = dataset(), dataset("synthetic-test", "sealed_test")
        aliases = {"synthetic:" + b["records"][0]["subject_id"]: "synthetic:" + a["records"][0]["subject_id"]}
        self.assertGreater(audit_overlap(a, b, aliases=aliases)["counts"]["subject_overlap_records"], 0)
        rows = rows_with_context(a)
        duplicate = {**rows[0], "record_id": "another-id"}
        kept, removed = deduplicate(rows + [duplicate])
        self.assertEqual(len(kept), len(rows))
        self.assertEqual(len(removed), 1)
        with self.assertRaises(ValidationError):
            deduplicate(rows + [{**duplicate, "label": not duplicate["label"]}])


@unittest.skipUnless(importlib.util.find_spec("sklearn"), "optional research dependencies not installed")
class ModelingTests(RegistryFixture):
    def test_preprocessing_is_fit_only_and_export_matches(self):
        import numpy as np
        from sklearn.linear_model import LogisticRegression
        from g2t.research.modeling import fit_preprocessor, transform, _fit, decision, feature_matrix
        x = np.array([[1.0, np.nan], [3.0, 8.0]])
        pre = fit_preprocessor(x)
        self.assertEqual(pre["medians"], [2.0, 8.0])
        transform(np.array([[100000.0, 999.0]]), pre)
        self.assertEqual(pre["medians"], [2.0, 8.0])
        rows = dataset()["records"]
        names = ["expression_decile", "sequence_length"]
        weights = _fit(rows, names, 1)
        estimator = LogisticRegression(C=1, max_iter=3000, solver="lbfgs", random_state=20261016)
        estimator.fit(transform(feature_matrix(rows, names), weights["preprocessing"]), [r["label"] for r in rows])
        np.testing.assert_allclose(decision(rows, names, weights), estimator.decision_function(transform(feature_matrix(rows, names), weights["preprocessing"])), atol=1e-12)

    def test_complete_frozen_pipeline_and_one_shot_reveal(self):
        from g2t.research.modeling import lock_plan, train_model, freeze_test, evaluate_test
        train, test = dataset(), dataset("synthetic-test", "sealed_test", n=4)
        self.register(train)
        self.register(test, "sealed_test")
        plan = lock_plan(self.registry, train["dataset_id"], test["dataset_id"], "synthetic-plan")
        self.assertNotIn("label", plan["feature_names"])
        model = train_model(self.registry, "synthetic-plan", "synthetic-model")
        self.assertFalse(set(model["fit_patients"]) & set(model["calibration_patients"]))
        frozen = freeze_test(self.registry, "synthetic-model", "synthetic-run")
        self.assertTrue(all("label" not in p for p in frozen["predictions"]))
        outcomes = [{k: r[k] for k in ("record_id", "subject_id", "peptide")} | {"label": i % 4 == 3} for i, r in enumerate(test["records"])]
        bad = copy.deepcopy(outcomes)
        bad[0]["peptide"] = "WRONGSEQ"
        with self.assertRaises(ValidationError):
            evaluate_test(self.registry, "synthetic-run", bad, self.root / test["dataset_id"])
        report = evaluate_test(self.registry, "synthetic-run", outcomes, self.root / test["dataset_id"])
        self.assertEqual(report["metrics"]["candidate_count"], 16)
        self.assertEqual(report["metrics"]["positive_count"], 4)
        self.assertFalse(report["baselines"]["binding"]["available"])
        with self.assertRaises(ValidationError):
            evaluate_test(self.registry, "synthetic-run", outcomes, self.root / test["dataset_id"])
        with self.assertRaises(ValidationError):
            train_model(self.registry, "synthetic-plan", "synthetic-model-2")
        renamed = copy.deepcopy(test)
        renamed["dataset_id"] = "synthetic-test-renamed"
        self.registry.register(renamed, raw_artifact=self.root / test["dataset_id"], role="sealed_test")
        with self.assertRaises(ValidationError):
            lock_plan(self.registry, train["dataset_id"], renamed["dataset_id"], "renamed-plan")
        self.assertTrue(self.registry.verify()["verified"])

    def test_reject_inspected_and_mismatched_endpoints(self):
        from g2t.research.modeling import lock_plan
        train, test = dataset(), dataset("synthetic-test", "sealed_test")
        test["endpoint"] = "peptide_presentation"
        self.register(train)
        self.register(test, "sealed_test")
        with self.assertRaises(ValidationError):
            lock_plan(self.registry, train["dataset_id"], test["dataset_id"], "wrong-plan")

    def test_code_change_refuses_training(self):
        from g2t.research.modeling import lock_plan, train_model
        from g2t.research import modeling
        train, test = dataset(), dataset("synthetic-test", "sealed_test")
        self.register(train)
        self.register(test, "sealed_test")
        lock_plan(self.registry, train["dataset_id"], test["dataset_id"], "fingerprint-plan")
        with patch.object(modeling, "fingerprint", return_value="changed"), self.assertRaises(ValidationError):
            train_model(self.registry, "fingerprint-plan", "wrong-model")

    def test_sealed_nci_adapter_does_not_read_label_column(self):
        from g2t.research.nci import EXPRESSION, import_nci
        from g2t.research import nci
        # Missing target column is deliberate: feature-only extraction must work.
        row = {EXPRESSION: "5", "Exome VAF Decile": "6", "seen in RNA (1=Yes,0=No)": "1", "ID": "1234", "Mut Epitope": "ACDEFGHIKLMNPQRSTVWY", "Variant key": "synthetic-variant", "transcript ID": "synthetic-transcript"}
        with patch.object(nci, "_rows", return_value=iter([(2, row)])), patch.object(nci, "file_digest", return_value="0" * 64):
            self.assertIsNone(import_nci(Path("not-opened"), "sealed_test")["records"][0]["label"])


if __name__ == "__main__":
    unittest.main()
