import importlib.util
from pathlib import Path
import unittest


spec = importlib.util.spec_from_file_location("public_validation", Path(__file__).parents[1] / "scripts/validate_public_cancer_data.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class PublicDataTests(unittest.TestCase):
    def test_species_guard_even_with_all_features(self):
        all_features = {"expression_decile", "vaf_decile", "rna_variant_present"}
        self.assertFalse(module.model_compatibility("canine", "mutation_window", "t_cell_response", all_features)["eligible_for_saved_model_validation"])
        self.assertTrue(module.model_compatibility("human", "mutation_window", "t_cell_response", all_features)["eligible_for_saved_model_validation"])

    def test_presentation_cannot_be_t_cell_outcome(self):
        result = module.model_compatibility("canine", "presented_peptide", "peptide_presentation", set())
        self.assertFalse(result["eligible_for_saved_model_validation"])
        self.assertTrue(any("T-cell" in reason for reason in result["blockers"]))
        self.assertFalse(result["clinical_validation"])

    def test_qc_keeps_invalid_and_duplicate_rows_visible(self):
        rows = [{"peptide": "ACDEFGHIK", "length": 9, "source_row": 3},
                {"peptide": "ACDEFGHIK", "length": 8, "source_row": 4},
                {"peptide": "ACDEXGHIK", "length": 9, "source_row": 5}]
        qc = module.sequence_qc(rows)
        self.assertEqual(qc["rows"], 3)
        self.assertEqual(qc["duplicate_sequence_rows"], 1)
        self.assertEqual(qc["invalid_sequence_rows"], [5])
        self.assertEqual(qc["length_mismatch_rows"], [4])

    def test_html_wrapped_count_files_are_parsed_as_text(self):
        text = '<html><body><p>CodeClass,Name,Accession,Count Endogenous,CD8A,NM_001,12 Negative,NEG_A(0),ERCC_001,0</p></body></html>'
        probes = module.parse_panel(text)
        self.assertEqual([p["count"] for p in probes], [12, 0])
        self.assertEqual(probes[0]["gene"], "CD8A")
        with self.assertRaises(ValueError):
            module.parse_panel("<html>repository error, not assay counts</html>")

    def test_source_checksum_changes_when_source_changes(self):
        import tempfile
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "source"
            path.write_text("original")
            before = module.sha256(path)
            path.write_text("changed")
            self.assertNotEqual(before, module.sha256(path))
