import copy
import unittest
import hashlib
from pathlib import Path
import tempfile

from g2t.benchmark import _auc
from g2t.contracts import ValidationError
from g2t.evaluation import _metrics, evaluate_outcomes, freeze_assay_candidates, freeze_cohort
from g2t.models import NUMERIC_FIELDS
from support import demo_payload


def cohort():
    cases = []
    for case_id in ("EVAL-001", "EVAL-002"):
        payload = demo_payload()
        payload["case"].update(case_id=case_id, data_class="research")
        payload["candidates"] = payload["candidates"][:2]
        for index, c in enumerate(payload["candidates"]):
            c.update({feature: 0.9 if index == 0 else 0.1 for feature in NUMERIC_FIELDS})
            c.update({feature: 0.1 if index == 0 else 0.9 for feature in ("uncertainty", "escape_risk", "self_similarity_risk")})
            c["peptide"] = "ACDEFGHIK" if index == 0 else "LMNPQRSTV"
        cases.append(payload)
    return cases


def outcomes(frozen):
    return {"dataset_id": "unit-test-only", "source": "artificial test fixture", "assay_method": "test labels",
            "artifact_sha256": "0" * 64, "endpoint": "t_cell_response",
            "records": [{"case_id": r["case_id"], "candidate_id": r["candidate_id"], "peptide": r["peptide"],
                         "label": r["candidate_id"] == "SYN-NEO-001"} for r in frozen["predictions"]]}


class EvaluationTests(unittest.TestCase):
    def test_assay_path_retains_missing_metadata_without_inventing_patient_case(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "assay.txt"
            source.write_bytes(b"artificial test assay source")
            digest = hashlib.sha256(source.read_bytes()).hexdigest()
            payload = cohort()[0]
            document = {"study_id": "test", "source": "test-fixture", "feature_mapping": "test-only",
                        "artifact_sha256": digest,
                        "records": [{"case_id": payload["case"]["case_id"], "candidate": c} for c in payload["candidates"]]}
            frozen = freeze_assay_candidates(document, development_case_ids=[], assay_artifact=source)
            self.assertNotIn("genome_build", frozen)
            self.assertEqual(len(frozen["predictions"]), 2)
            labels = outcomes(frozen)
            labels["artifact_sha256"] = digest
            report = evaluate_outcomes(frozen, labels, assay_artifact=source, bootstrap_replicates=0)
            self.assertTrue(report["source_artifact_verified"])
            source.write_bytes(b"modified source")
            with self.assertRaisesRegex(ValidationError, "source artifact digest mismatch"):
                evaluate_outcomes(frozen, labels, assay_artifact=source)

    def test_known_auc_and_tie_aware_average_precision(self):
        self.assertEqual(_auc([True, False], [1, 0]), 1)
        self.assertEqual(_auc([True, False], [0, 1]), 0)
        self.assertEqual(_auc([True, False], [1, 1]), 0.5)
        self.assertIsNone(_auc([False], [1]))
        tied = [{"case_id": "A", "candidate_id": str(i), "score": 1, "label": bool(i)} for i in range(2)]
        self.assertEqual(_metrics(tied, 2)["average_precision"], 0.5)

    def test_complete_experimental_evaluation(self):
        frozen = freeze_cohort(cohort(), development_case_ids=["HCC1395-REFERENCE"], top_k=1)
        report = evaluate_outcomes(frozen, outcomes(frozen), bootstrap_replicates=20)
        self.assertEqual(report["metrics"]["auroc"], 1)
        self.assertEqual(report["metrics"]["macro_recall_at_k"], 1)
        self.assertIn("average_precision", report["patient_cluster_bootstrap_95_intervals"])
        self.assertEqual(report["clinical_readiness"], "not established")

    def test_rejects_overlapping_development_cases(self):
        with self.assertRaisesRegex(ValidationError, "overlaps"):
            freeze_cohort(cohort(), development_case_ids=["EVAL-001"])
        payload = cohort()[0]
        payload["case"]["case_id"] = "HCC1395-REFERENCE"
        with self.assertRaisesRegex(ValidationError, "development fixture"):
            freeze_cohort([payload], development_case_ids=[])

    def test_rejects_tampered_predictions(self):
        frozen = freeze_cohort(cohort(), development_case_ids=[])
        labels = outcomes(frozen)
        frozen["predictions"][0]["score"] = 0.123
        with self.assertRaisesRegex(ValidationError, "digest mismatch"):
            evaluate_outcomes(frozen, labels)

    def test_rejects_silent_exclusions_duplicate_labels_and_peptide_mismatch(self):
        frozen = freeze_cohort(cohort(), development_case_ids=[])
        original = outcomes(frozen)
        variants = []
        altered = copy.deepcopy(original)
        altered["records"].pop()
        variants.append(altered)
        altered = copy.deepcopy(original)
        altered["records"].append(altered["records"][0])
        variants.append(altered)
        altered = copy.deepcopy(original)
        altered["records"][0]["peptide"] = "WRONGPEPTIDE"
        variants.append(altered)
        altered = copy.deepcopy(original)
        altered["records"][0]["label"] = "false"
        variants.append(altered)
        for labels in variants:
            with self.subTest(labels=labels), self.assertRaises(ValidationError):
                evaluate_outcomes(frozen, labels)
