"""Real-source reproduction and canine data audit; not a treatment experiment.

Never edits the downloaded artifacts or the frozen model. Species and assay
endpoints are not interchangeable; incompatible canine inputs are not scored.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def model_compatibility(species, unit, endpoint, available):
    reasons = []
    if species != "human":
        reasons.append("saved model was developed on human data; no canine validation")
    if unit != "mutation_window":
        reasons.append("assay unit is not a mutation/transcript window")
    if endpoint != "t_cell_response":
        reasons.append("assay endpoint is not experimental T-cell recognition")
    for feature in ("expression_decile", "vaf_decile", "rna_variant_present"):
        if feature not in available:
            reasons.append("missing source measurement: " + feature)
    return {"eligible_for_saved_model_validation": not reasons, "blockers": reasons,
            "clinical_validation": False}


class TextOnly(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts = []

    def handle_data(self, value):
        self.parts.append(value)


def parse_panel(text):
    # The repository's .RCC files really are Cocoa HTML wrappers around raw
    # count text; preserve originals and parse as text, never execute/render HTML.
    if "<html" in text.lower():
        parser = TextOnly()
        parser.feed(text)
        text = " ".join(parser.parts)
    if "CodeClass,Name,Accession,Count" not in text:
        raise ValueError("unrecognized public panel count header")
    probes = [{"code_class": cls, "gene": gene, "accession": acc, "count": int(count)}
              for cls, gene, acc, count in re.findall(
                  r"\b(Endogenous|Housekeeping|Positive|Negative),([^,\s]+),([^,\s]+),(\d+)\b", text)]
    if not probes:
        raise ValueError("no recognized panel probe counts")
    return probes


def sequence_qc(records):
    sequences = [r["peptide"] for r in records]
    invalid = [r["source_row"] for r in records if not isinstance(r["peptide"], str) or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{8,30}", r["peptide"])]
    mismatched = [r["source_row"] for r in records if len(r["peptide"]) != r["length"]]
    return {"rows": len(records), "unique_sequences": len(set(sequences)), "duplicate_sequence_rows": len(sequences)-len(set(sequences)),
            "invalid_sequence_rows": invalid, "length_mismatch_rows": mismatched,
            "length_distribution": dict(sorted(Counter(map(len, sequences)).items()))}


def canine_audit(root, manifest):
    import pandas as pd
    tables, sequence_sets, taa_sequences, genes = [], {}, set(), set()
    for number in range(2, 7):
        path = root / f"canine_DataS{number}.xlsx"
        checksum = sha256(path)
        raw = pd.read_excel(path, sheet_name="All Peptides", header=1)
        raw.columns = [str(c).strip() for c in raw.columns]
        key = "Peptide" if "Peptide" in raw else "Peptides"
        records = []
        for i, r in enumerate(raw.to_dict("records"), start=3):
            if not isinstance(r[key], str) or pd.isna(r["Length"]) or float(r["Length"]) != int(r["Length"]):
                raise ValueError("invalid source sequence/length at spreadsheet row " + str(i))
            records.append({"source_row": i, "peptide": r[key].strip(), "length": int(r["Length"])})
        qc = sequence_qc(records)
        if qc["invalid_sequence_rows"] or qc["length_mismatch_rows"]:
            raise ValueError("source sequence QC failed; no silent row removal")
        all_sequences = {r["peptide"] for r in records}
        short = {p for p in all_sequences if 8 <= len(p) <= 14}
        shared = pd.read_excel(path, sheet_name="Identical with Human", header=1)
        shared.columns = [str(c).strip() for c in shared.columns]
        shared_sequences = set(shared["Peptide"].dropna().astype(str).str.strip())
        taa = pd.read_excel(path, sheet_name="TAA", header=1)
        taa.columns = [str(c).strip() for c in taa.columns]
        taa_peptides = set(taa["Peptide"].dropna().astype(str).str.strip())
        gene_key = next(c for c in taa if c.lower() == "cancer gene name")
        gene_values = set(taa[gene_key].dropna().astype(str).str.strip())
        if shared_sequences - all_sequences or taa_peptides - shared_sequences:
            raise ValueError("source supplemental-sheet peptide membership mismatch")
        if checksum != sha256(path):
            raise ValueError("source workbook changed during analysis")
        taa_sequences.update(taa_peptides)
        genes.update(gene_values)
        sequence_sets[number] = all_sequences
        tables.append({"data_file": f"Data S{number}", "source_sha256": checksum, **qc,
                       "unique_sequences_8_to_14": len(short), "source_annotated_human_shared_sequences": len(shared_sequences),
                       "shared_fraction_of_8_to_14_sequences": len(shared_sequences)/len(short),
                       "taa_unique_peptides": len(taa_peptides), "taa_unique_gene_labels": len(gene_values),
                       "no_source_workbook_changes": True})
    left, right = sequence_sets[2], sequence_sets[3]
    panels = []
    for item in manifest["files"]:
        if not item["filename"].startswith("canine_panel_"):
            continue
        path = Path(item["path"])
        probes = parse_panel(path.read_text(encoding="utf-8"))
        panels.append({"filename": item["filename"], "original_filename": item["original_filename"],
                       "source_md5_matches_repository": hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest() == item["md5"],
                       "probe_count": len(probes), "code_class_counts": dict(Counter(p["code_class"] for p in probes)),
                       "unique_probe_ids": len({(p["gene"], p["accession"]) for p in probes}),
                       "raw_count_min": min(p["count"] for p in probes), "raw_count_max": max(p["count"] for p in probes),
                       "format": "source HTML-wrapped panel-count text; no executable content processed",
                       "normalization_or_treatment_effect_estimation_performed": False})
    return {"run_date": "2026-11-23", "species": "canine", "analysis": "published-data integrity and presentation-assay consistency audit, not immunogenicity prediction",
            "presentation_tables": tables, "total_peptide_rows": sum(t["rows"] for t in tables),
            "unique_peptides_across_tables": len(set.union(*sequence_sets.values())), "tumor_subjects": 4,
            "immunopurification_experiments": 5,
            "taa_union_peptide_count": len(taa_sequences), "taa_union_gene_label_count": len(genes),
            "paper_reported_taa_peptides": 273, "paper_reported_taa_genes": 179,
            "paper_taa_peptide_count_reproduced": len(taa_sequences) == 273,
            "paper_taa_gene_count_reproduced": len(genes) == 179,
            "lola_two_antibody_methods": {"intersection": len(left & right), "union": len(left | right),
                                         "jaccard": len(left & right)/len(left | right),
                                         "interpretation": "same tumor, different immunopurification methods; descriptive overlap, not independent patients or vaccine response"},
            "glioma_panel_files": panels,
            "saved_model_compatibility": model_compatibility("canine", "presented_peptide", "peptide_presentation", set()),
            "model_inference_performed": False, "auroc": None, "average_precision": None,
            "limitations": ["Detected presentation is not T-cell recognition, mutation specificity, safety or vaccine efficacy.",
                            "Presentation lists are positive observations; absence is not an experimentally tested negative.",
                            "HLA annotations in shared-peptide sheets describe human database observations, not the individual dog's DLA restriction.",
                            "8-30 aa source rows and 8-14 aa presentation comparisons have different denominators.",
                            "Source 1% FDR is reported, not independently reprocessed from raw mass spectra.",
                            "NanoString panel counts are not RNA-seq expression deciles, somatic VAFs, or candidate-specific RNA detection.",
                            "No clinical or treatment-effect claim is assessed; human model was not applied to dogs."]}


def human_replay(root, registry_path, output):
    import numpy as np
    from sklearn.metrics import average_precision_score, roc_auc_score, brier_score_loss
    from g2t.contracts import load_json
    from g2t.external.metrics import top_coverage
    from g2t.external.runner import load_model
    from g2t.evaluation import _metrics
    from g2t.research.nci import import_nci
    from g2t.research.registry import Registry, digest, normalize_dataset
    from g2t.research.modeling import probabilities, _calibration
    source = root / "NCI_NmersTestingSet_original.txt"
    features = normalize_dataset(import_nci(source, "sealed_test"), "sealed_test")
    registry = Registry(registry_path)
    try:
        original_head = registry.verify()["head_hash"]
        model, _ = load_model(registry, "nci-window-model-01")
        original_model_hash = digest(model)
        frozen = registry.get_object("nci-window-test-01", "predictions")
        historical = registry.get_object("nci-window-test-01-screened-evaluation", "evaluation")
        if sha256(source) != frozen["source_sha256"]:
            raise ValueError("re-downloaded source differs from original frozen source")
        scores = probabilities(features["records"], model)
        saved = {r["record_id"]: r for r in frozen["predictions"]}
        if set(saved) != {r["record_id"] for r in features["records"]}:
            raise ValueError("source candidate identities differ")
        for row in features["records"]:
            if any(row[k] != saved[row["record_id"]][k] for k in ("subject_id", "peptide", "features")):
                raise ValueError("source feature or identity mismatch")
        deviation = max(abs(p-saved[r["record_id"]]["probability"]) for r, p in zip(features["records"], scores))
        if deviation > 1e-12:
            raise ValueError("new inference disagrees with saved predictions")
        # Commit reproduction predictions to a separate artifact before parsing
        # outcomes. This cohort is ALREADY inspected; this is not fresh blinding.
        save(output.parent / "human_replayed_predictions.json", {
            "analysis": "retrospective reproduction, already-inspected cohort", "model_digest": original_model_hash,
            "source_sha256": sha256(source), "predictions": [
                {"record_id": r["record_id"], "subject_id": r["subject_id"], "research_score": p} for r, p in zip(features["records"], scores)]})
        with source.open(encoding="utf-8-sig", newline="") as stream:
            raw = list(csv.DictReader(stream, delimiter="\t"))
        by_id, mapping = {}, {"1": True, "0": False, "unscreened": None}
        for i, row in enumerate(raw, 2):
            status = row["Screening Status"].strip()
            if status not in mapping:
                raise ValueError("unknown outcome status; do not infer a negative")
            by_id[f"nci-row-{i:06d}"] = mapping[status]
        all_rows = [{"case_id": r["subject_id"], "candidate_id": r["record_id"], "score": p, "label": by_id[r["record_id"]]}
                    for r, p in zip(features["records"], scores)]
        labeled = [r for r in all_rows if r["label"] is not None]
        baseline = [{**row, "score": feature["features"]["expression_decile"]} for row, feature in zip(all_rows, features["records"]) if row["label"] is not None]
        if any(r["score"] is None for r in baseline):
            raise ValueError("baseline coverage changed")
        metrics = _metrics(labeled, 10)
        y, p = [r["label"] for r in labeled], [r["score"] for r in labeled]
        reference = {"auroc": float(roc_auc_score(y, p)), "average_precision": float(average_precision_score(y, p)),
                     "brier_score": float(brier_score_loss(y, p))}
        for name in ("auroc", "average_precision"):
            tolerance = 1e-6 if name == "auroc" else 1e-12
            if abs(metrics[name]-historical["metrics_assayed_only" if "metrics_assayed_only" in historical else "metrics_screened_only"][name]) > tolerance:
                raise ValueError("historical metric not reproduced")
            if abs(metrics[name]-reference[name]) > tolerance:
                raise ValueError("independent metric implementation disagrees")
        if digest(registry.get_object("nci-window-model-01")) != original_model_hash or registry.verify()["head_hash"] != original_head:
            raise ValueError("original model/registry changed")
        return {"run_date": "2026-11-23", "species": "human", "analysis": "real-data numerical reproduction; not a new independent external validation",
                "source_sha256": sha256(source), "model_digest": original_model_hash, "model_refit": False,
                "candidate_count": len(all_rows), "patients": len({r["case_id"] for r in all_rows}),
                "assayed_count": len(labeled), "unknown_count": len(all_rows)-len(labeled), "metrics_assayed_only": metrics,
                "expression_baseline_assayed_only": _metrics(baseline, 10), "full_cohort_top_k": top_coverage(all_rows, 10),
                "calibration_assayed_only": _calibration(labeled), "sklearn_reference_metrics": reference,
                "max_absolute_difference_from_original_predictions": deviation, "historical_results_reproduced": True,
                "original_model_unchanged": True, "original_registry_unchanged": True,
                "mean_model_output": float(np.mean(p)), "observed_positive_fraction": sum(y)/len(y),
                "independent_external_validation": False, "clinical_validation": False,
                "limitations": ["This NCI cohort was previously inspected; re-downloading does not make it independent.",
                                "Only screened rows support assay metrics. Unknown outcomes remain null.",
                                "Source mutation-window recognition is not vaccine efficacy or survival.",
                                "The original analysis required a post-freeze outcome-schema amendment; this replay preserves that exploratory status.",
                                "Probabilities overpredict observed responses; do not use as clinical likelihoods."]}
    finally:
        registry.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("canine", "human"))
    parser.add_argument("--root", type=Path, default=Path("work/public_validation_20261123"))
    parser.add_argument("--manifest", type=Path, default=Path("outputs/public_validation_20261123/download_manifest.json"))
    parser.add_argument("--registry", type=Path, default=Path("work/research-registry"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError("output exists; never overwrite a recorded analysis")
    manifest = json.loads(args.manifest.read_text())
    for record in manifest["files"]:
        if sha256(Path(record["path"])) != record["sha256"]:
            raise ValueError("source artifact changed after download verification")
    result = canine_audit(args.root, manifest) if args.mode == "canine" else human_replay(args.root, args.registry, args.output)
    result["download_manifest_sha256"] = sha256(args.manifest)
    result["analysis_script_sha256"] = sha256(Path(__file__))
    save(args.output, result)
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
