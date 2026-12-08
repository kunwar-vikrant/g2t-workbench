"""Recount qualification fields with a separate spreadsheet reader."""

from collections import Counter
import csv
import io
import json
from pathlib import Path
import re

from openpyxl import load_workbook

import qualify_fresh_peptide_sources as source


def main():
    report = json.loads((source.OUT / "qualification.json").read_text())
    plan = json.loads((source.OUT / "protocol.json").read_text())
    assert report["protocol_sha256"] == source.digest(source.OUT / "protocol.json")
    assert report["qualification_code_sha256"] == source.digest(Path(source.__file__))
    for path, item in plan["frozen_files"].items():
        assert source.digest(source.ROOT / path) == item["sha256"]
    source.ranker.verify()
    for case in report["downloaded_source_studies_checked"]:
        for item in case.get("sources", [case.get("source")]):
            assert source.digest(source.ROOT / item["file"]) == item["sha256"]
    cases = {case["study"]: case for case in report["downloaded_source_studies_checked"]}

    workbook = load_workbook(source.RAW / "gbm_table4.xlsx", read_only=True, data_only=True)
    try:
        rows = workbook["All"].iter_rows(values_only=True)
        header = next(rows)
        assert header == ("Patient", "Peptide Sequence", "HLA")
        counts = Counter(r[0] for r in rows if source.AA.fullmatch(str(r[1])))
    finally:
        workbook.close()
    assert dict(counts) == cases["Skadborg-CA209-9UP-2024"]["candidate_counts"]
    assert sum(counts.values()) == 560

    workbook = load_workbook(source.RAW / "bnt221_clinical_peptides.xlsx", read_only=True, data_only=True)
    try:
        rows = workbook["CD8"].iter_rows(values_only=True)
        header = next(rows)
        assert not any(re.search(r"rna|tpm|expression", str(v), re.I) for v in header)
        counts = Counter(r[0] for r in rows if r[0] and source.AA.fullmatch(str(r[2])))
    finally:
        workbook.close()
    assert dict(counts) == cases["Borgers-BNT221-clinical-2025"]["source_short_peptide_rows_by_patient_before_deduplication"]

    with (source.RAW / "lung_tested_neoantigens.csv").open() as f:
        rows = csv.reader(f)
        header = next(rows)
        pt, peptide, table = [header.index(k) for k in ("accel_id", "mt_epitope_seq", "table_name")]
        counts = Counter(r[pt] for r in rows if source.AA.fullmatch(r[peptide]) and re.search(r"HLA-[ABC]\*", r[table]))
    assert dict(counts) == cases["Nicholas-NSCLC-2026"]["short_class_I_assayed_candidates_by_patient"]
    assert max(counts.values()) == 10

    workbook = load_workbook(source.RAW / "ovarian_neovax_tables.xlsx", read_only=True, data_only=True)
    try:
        lengths = Counter(str(len(r[4])) for r in workbook["Table 3 NeoVax Peptides"].iter_rows(min_row=2, values_only=True)
                          if isinstance(r[4], str) and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", r[4]))
    finally:
        workbook.close()
    assert dict(lengths) == cases["Ovarian-NeoVax-2026"]["vaccine_peptide_length_counts"]
    assert sum(lengths.values()) == 162 and min(map(int, lengths)) == 17

    initial = json.loads((source.OUT / "qualification_before_serialization_fix.json").read_text())
    current = dict(report)
    for value in (initial, current):
        value.pop("qualification_code_sha256")
    assert initial == current
    assert report["comparison_run"] is False and report["confirmed_hit_gain"] is None
    assert not (source.OUT / "evaluation.json").exists()
    result = {"qualification_code_and_sources_verified": True,
        "original_models_and_scorers_unchanged": True,
        "separate_openpyxl_reader_reconciled_GBM_BNT221_and_ovarian_counts": True,
        "lung_class_I_panel_size_recount_passed": True,
        "JSON_replay_fix_preserved_qualification_results": True,
        "no_ranking_result_reported_without_eligible_data": True,
        "qualification_sha256": source.digest(source.OUT / "qualification.json"),
        "verifier_sha256": source.digest(Path(__file__))}
    source.ranker.save(source.OUT / "verification.json", result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
