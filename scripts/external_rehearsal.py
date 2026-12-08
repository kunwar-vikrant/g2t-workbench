"""Exercise the saved NCI model on synthetic fixtures in a NEW registry copy.

This is a software rehearsal, never an independent biological validation. It
does not contact a lab, access new patient data, or alter the original registry.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sqlite3

from g2t.external.cli import run as external_cli
from g2t.external.runner import load_model
from g2t.research.registry import FEATURES, Registry, digest, file_digest


def save(path, value):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-registry", type=Path, default=Path("work/research-registry"))
    parser.add_argument("--root", type=Path, default=Path("outputs/external_software_rehearsal"))
    args = parser.parse_args()
    if args.root.exists():
        raise ValueError("rehearsal folder exists; use a new destination, never overwrite an earlier run")
    source = Registry(args.source_registry)
    try:
        source.verify()
        model, _ = load_model(source, "nci-window-model-01")
        original_model_digest = digest(model)
        original_registry_head = source.verify()["head_hash"]
        args.root.mkdir(parents=True)
        registry_root = args.root / "registry"
        registry_root.mkdir()
        # SQLite backup preserves the immutable history and prior inspection
        # status; copying just model weights would lose overlap reference data.
        with sqlite3.connect(registry_root / "registry.sqlite") as destination:
            source.db.backup(destination)
        shutil.copytree(args.source_registry / "sources", registry_root / "sources")
    finally:
        source.close()
    letters, records = "ACDEFGHIKLMNPQRSTVWY", []
    for subject in range(4):
        for candidate in range(8):
            sequence = "".join(letters[hashlib.sha256(f"software-only:{subject}:{candidate}:{i}".encode()).digest()[0] % 20] for i in range(25))
            features = dict.fromkeys(FEATURES)
            features.update(expression_decile=float(candidate+1), vaf_decile=float(candidate%6+3), rna_variant_present=1.0)
            records.append({"record_id": f"synthetic-row-{subject}-{candidate}", "subject_id": f"SYNTHETIC-{subject}",
                            "peptide": sequence, "hla_allele": None, "assay_context": "synthetic mutation unit; no experiment performed",
                            "source_row": str(len(records)+1), "features": features, "label": None})
    raw = args.root / "synthetic_feature_source.json"
    save(raw, {"data_class": "synthetic_software_fixture", "records": records})
    features = {"dataset_id": "synthetic-external-rehearsal", "study_id": "Synthetic software rehearsal only",
                "subject_namespace": "SYNTHETIC-EXTERNAL", "unit": "mutation_window", "endpoint": "t_cell_response",
                "assay_method": "No experiment: synthetic software fixture", "label_definition": "Artificial fixtures only, not biological labels",
                "source": {"url": "https://example.invalid/synthetic-software-fixture", "sha256": file_digest(raw),
                           "license": "Synthetic G2T fixture; not patient data", "version": "1"},
                "feature_methods": dict.fromkeys(FEATURES, "Artificial fixture values in documented field units; no measurements"),
                "upstream_predictor": {"name": "none", "version": "none", "training_overlap": "Synthetic software fixtures, not a biological cohort"},
                "records": records}
    save(args.root / "cohort_features.json", features)
    protocol = {"purpose": "software_rehearsal", "feature_equivalence": {
        name: "Artificial source-like units for testing the input contract, not scientific equivalence evidence"
        for name in model["feature_names"] if name in FEATURES},
        "assay_equivalence": "No biological assay: software rehearsal only", "identity_review": "Artificial identities, no patients",
        "aliases": {}, "top_k": 3, "missing_outcomes": "screened_only", "max_missing_fraction": 0.25,
        "bootstrap_replicates": 200, "seed": 20261119}
    protocol_path = args.root / "protocol.json"
    save(protocol_path, protocol)
    outcomes = {k: features[k] for k in ("dataset_id", "unit", "endpoint", "assay_method")}
    outcomes["records"] = [{k: r[k] for k in ("record_id", "subject_id", "peptide", "hla_allele", "assay_context")} |
                           {"label": None if i % 8 == 7 else i % 8 == 6} for i, r in enumerate(records)]
    outcomes_path = args.root / "outcomes.json"
    save(outcomes_path, outcomes)
    registry = Registry(registry_root)
    try:
        registry.register(features, raw_artifact=raw, role="sealed_test")
    finally:
        registry.close()
    def execute(action, output, **kwargs):
        arguments = argparse.Namespace(registry=registry_root, output=args.root / output, html=None,
                                       external_action=action, **kwargs)
        if action == "evaluate":
            arguments.html = args.root / "report.html"
        if external_cli(arguments) != 0:
            raise RuntimeError("external CLI rehearsal failed at " + action)
    common = {"model_id": "nci-window-model-01", "test_id": features["dataset_id"], "protocol": protocol_path}
    execute("audit", "audit.json", **common)
    execute("lock", "locked_protocol.json", protocol_id="external-rehearsal-plan", **common)
    execute("freeze", "frozen_predictions.json", protocol_id="external-rehearsal-plan", run_id="external-rehearsal-run")
    execute("evaluate", "evaluation.json", run_id="external-rehearsal-run", outcomes=outcomes_path)
    check = Registry(registry_root)
    source = Registry(args.source_registry)
    try:
        assert digest(check.get_object("nci-window-model-01")) == original_model_digest
        assert source.verify()["head_hash"] == original_registry_head
        save(args.root / "integrity_checks.json", {"purpose": "software_rehearsal_only", "model_unchanged": True,
                                                  "original_registry_unchanged": True, "copied_registry_integrity": check.verify(),
                                                  "external_biological_validation": False})
    finally:
        check.close()
        source.close()
    print("Synthetic software rehearsal complete. No biological performance claim: " + str(args.root / "report.html"))


if __name__ == "__main__":
    main()
