"""Read-only extraction of already-inspected TESLA source for registry auditing.

Requires the optional validation pandas/openpyxl environment. Does not train or
evaluate any model, alter the source workbook, or claim a new held-out cohort.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from g2t.contracts import ValidationError
from g2t.research.registry import FEATURES, Registry, file_digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--registry", type=Path, required=True)
    args = parser.parse_args()
    if file_digest(args.source) != "5cd384753464e981712af15dffa3b8cb5a3c2c5026e8cd80894a17f9df6236fe":
        raise ValidationError("TESLA source digest does not match inspected Table S4")
    columns = ["PATIENT_ID", "MHC", "ALT_EPI_SEQ", "NETMHC_PAN_BINDING_AFFINITY", "TUMOR_ABUNDANCE", "VALIDATED"]
    table = pd.read_excel(args.source, sheet_name="master-bindings-selected", usecols=columns)
    records = []
    for i, row in enumerate(table.to_dict("records"), start=2):
        if type(row["VALIDATED"]) is not bool:
            raise ValidationError("invalid original assay label")
        features = dict.fromkeys(FEATURES)
        features["binding_ic50_nm"] = float(row["NETMHC_PAN_BINDING_AFFINITY"])
        features["expression_tpm"] = None if pd.isna(row["TUMOR_ABUNDANCE"]) else float(row["TUMOR_ABUNDANCE"])
        records.append({"record_id": f"tesla-s4-row-{i:04d}", "subject_id": f"TESLA-P{int(row['PATIENT_ID']):02d}",
                        "peptide": row["ALT_EPI_SEQ"], "hla_allele": "HLA-" + row["MHC"],
                        "assay_context": f"TESLA S4 source assay row {i}; repeated contexts retained as in original analysis",
                        "source_row": str(i), "features": features, "label": row["VALIDATED"]})
    methods = dict.fromkeys(FEATURES, "Not supplied; null.")
    methods["binding_ic50_nm"] = "Published NetMHCpan prediction in nM; version not resolved; training overlap unknown."
    methods["expression_tpm"] = "Published TUMOR_ABUNDANCE (transcripts per million); 204 missing values retained."
    doc = {"dataset_id": "tesla-s4-inspected-v1", "study_id": "Wells-TESLA-Cell-2020", "subject_namespace": "TESLA-S4",
           "unit": "peptide_hla", "endpoint": "t_cell_response", "assay_method": "Published pMHC multimer-based recognition; original assay rows retained.",
           "label_definition": "Original VALIDATED boolean; already inspected during v0.2 development/evaluation. Never a fresh test cohort.",
           "source": {"url": "https://ars.els-cdn.com/content/image/1-s2.0-S0092867420311569-mmc4.xlsx", "sha256": file_digest(args.source),
                      "license": "Published supplementary material; publisher terms, not relicensed by G2T", "version": "Cell 2020 Table S4 original"},
           "feature_methods": methods, "upstream_predictor": {"name": "NetMHCpan", "version": "not resolved from table", "training_overlap": "unresolved; cannot claim predictor-training independence"}, "records": records}
    registry = Registry(args.registry)
    try:
        print(registry.register(doc, raw_artifact=args.source, role="inspected_evaluation"))
    finally:
        registry.close()


if __name__ == "__main__":
    main()
