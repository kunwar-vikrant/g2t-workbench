from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from g2t.benchmark import benchmark_pvac_reference
from g2t.importers import import_pvacseq_aggregated
from g2t.pipeline import analyze_payload
from support import demo_payload
from g2t.contracts import ValidationError
from g2t.models import NUMERIC_FIELDS


HEADER = "\t".join(
    [
        "ID", "Index", "Gene", "AA Change", "Best Peptide", "Allele", "Num Included Peptides",
        "Num Passing Peptides", "Pres %ile MT", "Pres %ile WT", "IM %ile MT", "RNA Expr",
        "RNA VAF", "Allele Expr", "RNA Depth", "DNA VAF", "Tier", "Evaluation",
    ]
)


class ImporterTests(unittest.TestCase):
    def test_rejects_unrecognized_source_without_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "input.tsv").write_text(HEADER + "\n")
            (root / "metrics.json").write_text("{}")
            with self.assertRaisesRegex(ValidationError, "explicit case metadata"):
                import_pvacseq_aggregated(root / "input.tsv", root / "metrics.json")

    def test_truncated_source_row_and_allele_threshold_flag(self) -> None:
        row = ["chr1-10-11-A-T", "1.GENE1.ENST1.missense.2A/T", "GENE1", "A2T", "PEPTIDEAA",
               "HLA-A*02:01", "4", "2", "0.2", "3.0", "0.4", "10", "0.4", "4", "100", "0.5", "Pass", "Pending", "500"]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tsv, metrics = root / "input.tsv", root / "metrics.json"
            tsv.write_text(HEADER + "\tIC50 MT\n" + "\t".join(row) + "\n")
            numbers = []
            for flag in (False, True):
                metrics.write_text(json.dumps({"use_allele_specific_binding_thresholds": flag,
                                              "allele_specific_binding_thresholds": {"HLA-A*02:01": 1000}}))
                result = import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
                numbers.append(result["candidates"][0]["mhc1_binding"])
            self.assertEqual(numbers, [0.5, 0.666667])
            tsv.write_text(HEADER + "\tIC50 MT\n" + "\t".join(row[:4]) + "\n")
            with self.assertRaisesRegex(ValidationError, "column count"):
                import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])

    def test_rejects_bad_source_numbers_and_zero_threshold(self) -> None:
        row = ["chr1-10-11-A-T", "1.GENE1.ENST1.missense.2A/T", "GENE1", "A2T", "PEPTIDEAA",
               "HLA-A*02:01", "4", "2", "0.2", "3.0", "0.4", "10", "0.4", "4", "100", "0.5", "Pass", "Pending"]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tsv, metrics = root / "input.tsv", root / "metrics.json"
            for bad in ("nan", "inf", "bad", "-1", "2"):
                row[15] = bad
                tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n")
                metrics.write_text("{}")
                with self.subTest(bad=bad), self.assertRaises(ValidationError):
                    import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
            row[15] = "0.5"
            tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n")
            metrics.write_text('{"binding_percentile_threshold": 0}')
            with self.assertRaisesRegex(ValidationError, "positive finite"):
                import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
            metrics.write_text(json.dumps({"binding_threshold": 10**500}))
            with self.assertRaisesRegex(ValidationError, "positive finite"):
                import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])

    def test_missing_features_stay_null_and_counts_do_not_enter_score(self) -> None:
        row = ["chr1-10-11-A-T", "1.GENE1.ENST1.missense.2A/T", "GENE1", "A2T", "PEPTIDEAA",
               "HLA-A*02:01", "4", "2", "0.2", "3.0", "0.4", "10", "0.4", "4", "100", "0.5", "Pass", "Pending"]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tsv, metrics = root / "input.tsv", root / "metrics.json"
            metrics.write_text("{}")
            tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n")
            first = import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
            row[7] = "0"
            tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n")
            second = import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
        a, b = first["candidates"][0], second["candidates"][0]
        self.assertEqual({k:a[k] for k in NUMERIC_FIELDS}, {k:b[k] for k in NUMERIC_FIELDS})
        for name in ("variant_confidence", "cancer_cell_fraction", "clonal_prevalence", "normal_tissue_safety", "uncertainty"):
            self.assertIsNone(a[name])

    def test_pvac_import_does_not_leak_reference_tier_into_features(self) -> None:
        row = [
            "chr1-10-11-A-T", "1.GENE1.ENST1.missense.2A/T", "GENE1", "A2T", "PEPTIDEAA",
            "HLA-A*02:01", "4", "2", "0.2", "3.0", "0.4", "10", "0.4", "4", "100", "0.5",
            "Pass", "Pending",
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tsv = root / "input.tsv"
            metrics = root / "metrics.json"
            tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n", encoding="utf-8")
            metrics.write_text(json.dumps({"allele_expr_threshold": 2.5, "binding_percentile_threshold": 2}), encoding="utf-8")
            first = import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
            row[-2] = "Poor"
            tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n", encoding="utf-8")
            second = import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])

        first_candidate = first["candidates"][0]
        second_candidate = second["candidates"][0]
        first_candidate["annotations"].pop("external_reference_tier")
        second_candidate["annotations"].pop("external_reference_tier")
        self.assertEqual(first_candidate, second_candidate)

    def test_missing_safety_evidence_blocks_imported_candidate(self) -> None:
        row = [
            "chr1-10-11-A-T", "1.GENE1.ENST1.missense.2A/T", "GENE1", "A2T", "PEPTIDEAA",
            "HLA-A*02:01", "4", "2", "0.2", "3.0", "0.4", "10", "0.4", "4", "100", "0.5",
            "Pass", "Pending",
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tsv = root / "input.tsv"
            metrics = root / "metrics.json"
            tsv.write_text(HEADER + "\n" + "\t".join(row) + "\n", encoding="utf-8")
            metrics.write_text("{}", encoding="utf-8")
            payload = import_pvacseq_aggregated(tsv, metrics, metadata=demo_payload()["case"])
            result = analyze_payload(payload)

        candidate = result["ranked_candidates"][0]
        self.assertFalse(candidate["eligible"])
        self.assertIn("missing feature: normal_tissue_safety", candidate["gate_failures"])
        report = benchmark_pvac_reference(payload)
        self.assertTrue(report["safety_behavior"]["passed"])


if __name__ == "__main__":
    unittest.main()
