import importlib.util
from pathlib import Path
import unittest


@unittest.skipUnless(importlib.util.find_spec("sklearn"), "optional research dependencies not installed")
class PartialOutcomeTests(unittest.TestCase):
    def test_unknown_never_becomes_negative_and_topk_coverage_is_separate(self):
        spec = importlib.util.spec_from_file_location("partial_nci", Path(__file__).parents[1] / "scripts/evaluate_nci_screened.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        predictions = [{"record_id": f"r{i}", "subject_id": "synthetic", "peptide": "ACDEFGHIK", "probability": score,
                        "features": {"expression_decile": 5-i}} for i, score in enumerate([0.9, 0.8, 0.2])]
        outcomes = [{k: p[k] for k in ("record_id", "subject_id", "peptide")} | {"label": label}
                    for p, label in zip(predictions, [None, True, False])]
        result = module.summarize(predictions, outcomes, top_k=1, replicates=5)
        self.assertEqual(result["metrics_screened_only"]["candidate_count"], 2)
        self.assertEqual(result["metrics_screened_only"]["positive_count"], 1)
        self.assertEqual(result["unassayed_records"], 1)
        self.assertEqual(result["all_candidate_top_k_coverage"]["unknown"], 1)
        self.assertEqual(result["all_candidate_top_k_coverage"]["precision_bounds_no_imputation"], [0, 1])
        self.assertFalse(result["fully_prespecified"])
        self.assertFalse(result["model_or_predictions_changed"])
        with self.assertRaises(ValueError):
            module.summarize(predictions, outcomes[:-1], replicates=5)
