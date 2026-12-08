"""Behavioral checks for the exploratory recognition ranker and split rules."""

import copy
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import test_central_peptide_recognition as ranker


def example_rows():
    rows, calls = [], {}
    for patient in range(6):
        for index in range(12):
            # Equal baseline scores let the recognition feature carry the signal.
            positive = index < 3
            peptide = "ACD" + ("FFFF" if positive else "DDDD") + "K"
            ref = f"p{patient}-{index}"
            rows.append({"cohort": "test", "patient": str(patient), "unit_ref": ref,
                         "peptide": peptide, "base_logit": 0.0})
            calls[ref] = "positive" if positive else "negative"
    return rows, calls


class CentralPeptideRankerTests(unittest.TestCase):
    def test_recognition_training_learns_an_assay_signal(self):
        rows, calls = example_rows()
        model = ranker.fit(rows, calls, 10.0)
        values = ranker.scores(rows[:12], model)
        self.assertGreater(min(values[:3]), max(values[3:]))
        self.assertTrue(np.isfinite(values).all())

    def test_zero_strength_preserves_exact_baseline_and_scoring_does_not_refit(self):
        rows, calls = example_rows()
        model = ranker.fit(rows, calls, 0.0)
        before = copy.deepcopy(model)
        panel = [{**row, "base_logit": i / 7.0} for i, row in enumerate(rows[:12])]
        panel.append({**panel[0], "unit_ref": "extreme", "peptide": "ACDIIIIK", "base_logit": -100.0})
        np.testing.assert_array_equal(ranker.scores(panel, model), [r["base_logit"] for r in panel])
        self.assertEqual(model, before)
        expected = {r["unit_ref"] for r in sorted(panel, key=lambda r: -r["base_logit"])[:10]}
        self.assertEqual(ranker.top(panel, model, "test"), expected)

    def test_invalid_sequence_fails_instead_of_silent_imputation(self):
        for sequence in ("ACDK", "ACDXXK"):
            with self.assertRaises(ValueError):
                ranker.peptide_features(sequence)

    def test_purge_excludes_patient_variant_and_near_sequences(self):
        held = [{"cohort": "c", "patient": "held", "peptide": "ACDEFGHIK",
                 "chromosome": "chr1", "position": 42, "ref": "A", "alt": "T"}]
        def row(patient, peptide, position):
            return {**held[0], "patient": patient, "peptide": peptide, "position": position}
        training = [row("held", "YYYYYYYYY", 80), row("b", "YYYYYYYYY", 42),
                    row("c", "ACDEFGHLK", 81), row("d", "ACDEFGHIK", 82),
                    row("e", "ACDEFGHAK", 83), row("f", "ACDEFGHIKK", 84),
                    row("safe", "YYYYYYYYY", 85)]
        retained, reasons = ranker.audit.purge(training, held)
        self.assertEqual([r["patient"] for r in retained], ["safe"])
        self.assertEqual(reasons, {"patient": 1, "same_DNA_variant": 1,
                                  "exact_one_edit_or_IL_sequence": 4})

    def test_inner_selection_keeps_validation_patients_and_sequences_out_of_fit(self):
        rows, calls = example_rows()
        # Distinct sequence families avoid removing all training data in this test.
        letters = "ACDEFG"
        for row in rows:
            letter = letters[int(row["patient"])]
            row["peptide"] = letter * 8
        original_fit, original_top = ranker.fit, ranker.top
        fitted_panels, scored_panels = [], []
        def checked_fit(training, labels, strength):
            model = original_fit(training, labels, strength)
            model["_training"] = training
            fitted_panels.append(len(training))
            return model
        def checked_top(panel, model, study):
            retained, reasons = ranker.audit.purge(model["_training"], panel)
            self.assertEqual(len(retained), len(model["_training"]), reasons)
            scored_panels.append(panel[0]["patient"])
            return original_top(panel, model, study)
        with patch.object(ranker, "fit", checked_fit), patch.object(ranker, "top", checked_top):
            ranker.choose(rows, calls, "test")
        self.assertEqual(len(scored_panels), 6 * len(ranker.STRENGTHS))
        self.assertEqual(len(fitted_panels), 3 * len(ranker.STRENGTHS) + 1)

    def test_heldout_labels_are_not_read_during_training_or_selection(self):
        rows, calls = example_rows()
        for row in rows:
            row["peptide"] = "ACDEFG"[int(row["patient"])] * 8
        heldout = [r for r in rows if r["patient"] == "0"]
        training, _ = ranker.audit.purge(rows, heldout)
        forbidden = {r["unit_ref"] for r in heldout}
        class TrainingOnlyLabels(dict):
            def __getitem__(self, key):
                if key in forbidden:
                    raise AssertionError("Held-out label read")
                return super().__getitem__(key)
        model, _ = ranker.choose(training, TrainingOnlyLabels(calls), "test")
        self.assertTrue(np.isfinite(ranker.scores(heldout, model)).all())


if __name__ == "__main__":
    unittest.main()
