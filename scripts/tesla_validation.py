"""Two-stage, label-isolated evaluation of the original TESLA Table S4.

Run with pandas available (the desktop bundled Python includes it). No workbook
is modified. Prepare freezes predictions using only the named predictor columns;
evaluate reads VALIDATED only after checking the frozen model and source digests.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import pandas as pd

from g2t.contracts import ValidationError, load_json
from g2t.evaluation import evaluate_outcomes, freeze_assay_candidates
from g2t.importers import _sha256
from g2t.models import NUMERIC_FIELDS


SOURCE = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867420311569-mmc4.xlsx"
FEATURE_COLUMNS = ["PATIENT_ID", "MHC", "ALT_EPI_SEQ", "NETMHC_PAN_BINDING_AFFINITY", "TUMOR_ABUNDANCE"]
MAPPING = ("TESLA S4 fixed mapping v1: predicted binding=500/(500+NETMHC_PAN_BINDING_AFFINITY); "
           "RNA expression=TUMOR_ABUNDANCE/(TUMOR_ABUNDANCE+2.5); missing abundance=null; "
           "all other numeric fields=null; no measured binding, stability, number-predicting, or assay labels used. "
           "Unit is a source assay row; repeated peptide/HLA pairs are retained and grouped by patient. "
           "Primary analysis=all source rows, top 10 per patient; no fitting or parameter search.")


def identifiers(row, index):
    patient = row["PATIENT_ID"]
    if pd.isna(patient) or float(patient) != int(patient):
        raise ValidationError("invalid TESLA patient ID")
    return f"TESLA-S4-P{int(patient):02d}", f"TESLA-S4-ROW{index+2:04d}"


def prepare(source: Path, expected_sha256: str, output: Path) -> None:
    digest = _sha256(source)
    if digest != expected_sha256:
        raise ValidationError("source checksum differs from explicitly pinned download")
    # usecols prevents assay results and measured binding from entering the feature table.
    data = pd.read_excel(source, usecols=FEATURE_COLUMNS)
    records = []
    for index, row in enumerate(data.to_dict("records")):
        case_id, candidate_id = identifiers(row, index)
        binding, abundance = row["NETMHC_PAN_BINDING_AFFINITY"], row["TUMOR_ABUNDANCE"]
        if not math.isfinite(binding) or binding < 0:
            raise ValidationError("invalid source binding prediction")
        if not pd.isna(abundance) and (not math.isfinite(abundance) or abundance < 0):
            raise ValidationError("invalid source abundance")
        candidate = {name: None for name in NUMERIC_FIELDS}
        candidate.update({"candidate_id": candidate_id, "gene": "UNKNOWN", "event_type": "other",
                          "peptide": row["ALT_EPI_SEQ"], "hla_alleles": ["HLA-" + row["MHC"]],
                          "tumor_clones": [], "mhc1_binding": round(500 / (500 + binding), 6),
                          "rna_expression": None if pd.isna(abundance) else round(abundance / (abundance + 2.5), 6),
                          "annotations": {"source": SOURCE, "source_excel_row": index+2,
                                          "gene_status": "not supplied by this table"}})
        records.append({"case_id": case_id, "candidate": candidate})
    document = {"study_id": "TESLA-Wells-2020-TableS4", "source": SOURCE,
                "artifact_sha256": digest, "feature_mapping": MAPPING, "records": records}
    frozen = freeze_assay_candidates(document, development_case_ids=["HCC1395-REFERENCE"],
                                     assay_artifact=source, top_k=10)
    with output.open("x", encoding="utf-8") as handle:
        json.dump(frozen, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(f"Frozen {len(records)} source assay rows; no outcome labels imported into predictions")


def evaluate(source: Path, frozen_path: Path, output: Path) -> None:
    frozen = load_json(frozen_path.read_text())
    if _sha256(source) != frozen["source_artifact_sha256"]:
        raise ValidationError("source checksum differs from frozen dataset")
    data = pd.read_excel(source, usecols=["PATIENT_ID", "ALT_EPI_SEQ", "VALIDATED"])
    records = []
    for index, row in enumerate(data.to_dict("records")):
        case_id, candidate_id = identifiers(row, index)
        if type(row["VALIDATED"]) is not bool:
            raise ValidationError("assay label must be an actual boolean")
        records.append({"case_id": case_id, "candidate_id": candidate_id,
                        "peptide": row["ALT_EPI_SEQ"], "label": row["VALIDATED"]})
    outcomes = {"dataset_id": "TESLA-Wells-2020-TableS4", "source": SOURCE,
                "artifact_sha256": frozen["source_artifact_sha256"], "endpoint": "t_cell_response",
                "assay_method": "study VALIDATED pMHC multimer-based T-cell recognition endpoint",
                "records": records}
    report = evaluate_outcomes(frozen, outcomes, assay_artifact=source, bootstrap_replicates=500)
    report["feature_mapping"] = frozen["feature_mapping"]
    report["source_artifact_sha256"] = frozen["source_artifact_sha256"]
    report["limitations"].extend([
        "Only predicted HLA binding and available tumor abundance are scored; other full-workbench features are absent.",
        "This is retrospective exploratory evaluation after developing the software, without a registered protocol or independent assessor.",
        "Pretrained NetMHCpan training overlap is not audited; the tested source peptides were preselected by study teams.",
        "The dataset cannot validate normal-tissue safety, manufacturing, patient benefit, or sequencing accuracy."])
    report["source_assay_row_count"] = len(records)
    report["expression_missing_count"] = sum(p["baseline_expression"] is None for p in frozen["predictions"])
    seen = set()
    repeated = 0
    for row in frozen["predictions"]:
        key = (row["case_id"], row["peptide"], tuple(row["hla_alleles"]))
        repeated += key in seen
        seen.add(key)
    report["repeated_patient_peptide_hla_rows"] = repeated
    with output.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"metrics": report["metrics"], "baseline_binding": report["baselines"]["baseline_binding"],
                      "intervals": report["patient_cluster_bootstrap_95_intervals"]}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "evaluate"])
    parser.add_argument("source", type=Path)
    parser.add_argument("--expected-sha256")
    parser.add_argument("--frozen", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.stage == "prepare":
        if not args.expected_sha256:
            parser.error("prepare requires --expected-sha256")
        prepare(args.source, args.expected_sha256, args.output)
    else:
        if not args.frozen:
            parser.error("evaluate requires --frozen")
        evaluate(args.source, args.frozen, args.output)
