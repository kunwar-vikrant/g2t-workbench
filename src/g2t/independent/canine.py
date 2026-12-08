"""Reviewed DLA assay adapter. Binding is not T-cell or cancer response."""
from __future__ import annotations

from collections import Counter
import hashlib
import json
from pathlib import Path
import zipfile

from .core import binding_label, file_hash, metrics, validate_join, write_new

SHA256 = "c1488cb899f3f57e5077db4086b1b6e93ef95762592a85b3a0bdc42c813548b4"
URL = "https://mdpi-res.com/d_attachment/cells/cells-12-01097/article_deploy/cells-12-01097-s001.zip"
PAPER = "https://doi.org/10.3390/cells12071097"
# Source order is essential: TSV9 is a duplicated short name for two sequences.
# Transcribed from, and visually checked against, the unmodified PDF table.
TABLE = [
    ("MTT9", "MTTKSVSFR", "++"), ("VSF9", "VSFRRLSHL", "++"),
    ("YNA9", "YNAELLVLM", "++"), ("DGA9", "DGAKIEYFL", "--"),
    ("VAM9", "VAMENQHTI", "++"), ("KLF9", "KLFSGELTK", "++"),
    ("VVL9", "VVLPTQNFR", "++"), ("ITN9", "ITNHRGFLK", "++"),
    ("TSV9", "TSVGRFFPL", "++"), ("RTI9", "RTISYTYPF", "++"),
    ("TSV9", "TSVGRVFPL", "++"), ("RVF9", "RVFEIGFIK", "--"),
    ("FSA9", "FSAGSYPLL", "++"), ("YPA9", "YPALGLHEF", "++"),
    ("EAG9", "EAGLASFIL", "+-"), ("PSN9", "PSNIGGMKI", "+-"),
    ("TNP9", "TNPSDAAAK", "--"), ("MSG9", "MSGNQYTEE", "--"),
]


def audit(archive, output):
    if file_hash(archive) != SHA256:
        raise ValueError("canine supplement checksum mismatch")
    with zipfile.ZipFile(archive) as source:
        table_hash = hashlib.sha256(source.read("Table S1 revised.pdf")).hexdigest()
    assays = {}
    for endpoint in ("dla_binding", "stable_dla_complex"):
        records = [{"record_id": f"sun2023-s1-{i:02d}", "source_table_row": i,
                    "species": "canine", "molecule": "DLA-88*001:04",
                    "endpoint": endpoint, "peptide": peptide, "source_name": name,
                    "observed_stability": stability, "label": binding_label(stability,endpoint),
                    "patient_id": None}
                   for i,(name,peptide,stability) in enumerate(TABLE,1)]
        assays[endpoint] = {"records": records, "positives": sum(r["label"] for r in records),
                            "negatives": sum(not r["label"] for r in records)}
    result = {"dataset_id": "sun2023-dla00104-refolding-s1", "source_url": URL,
        "publication": PAPER, "license": "CC BY 4.0 (article and supplementary table)",
        "archive_sha256": SHA256, "pdf_sha256": table_hash,
        "transcription_review": "text extraction and visual inspection of original Table S1, including footnotes; source row distinguishes duplicate TSV9 names",
        "outcomes_already_inspected": True, "species": "canine", "rows": len(TABLE),
        "categories": dict(Counter(r[2] for r in TABLE)), "assays": assays,
        "source_predictions": {"model": "NetMHCpan 4.0; published strong-binder selection, not our model",
            "selected_positive_rows": 18, "confirmed_stable": 12, "confirmed_any_binding": 14,
            "stable_fraction_among_selected": 12/18, "binding_fraction_among_selected": 14/18,
            "auroc": None, "sensitivity": None, "specificity": None,
            "why_unavailable": "No numeric per-peptide prediction or predicted-negative panel in Table S1; selection-biased sample. These fractions are not workbench accuracy."},
        "workbench_model_evaluated": False, "clinical_validation": False,
        "scope": "18 in-vitro refolding experiments for one DLA allele; mostly viral and one canine self peptide; no cancer T-cell outcomes",
        "blockers": ["Human peptide/window models are not canine DLA predictors.",
            "No frozen canine model with audited training provenance and these numeric predictions is installed.",
            "This source cannot validate personalized cancer targeting, tumor specificity, immune safety or clinical response.",
            "Related viral variants are not independent patients or independent biological replicates."],
        "required_next_cancer_benchmark": {"species": "canine", "endpoint": "t_cell_recognition",
            "fields": ["deidentified dog and study IDs", "DLA genotype", "mutant and wild-type peptide",
                       "prespecified tested candidate panel", "assay method and actual positive/negative/unknown outcomes",
                       "tumor/normal evidence", "frozen predictions before outcome access"],
            "not_found_in_reviewed_public_sources": True}}
    write_new(output, result)
    return {"rows":18, "strong":12, "weak":2, "nonbinding":4, "workbench_model_evaluated":False}


def evaluate_scores(dataset_path, predictions_path, output):
    """Future canine component evaluation is explicitly retrospective here.

    Operator provenance declarations are reported, not certified as independent.
    """
    dataset = json.loads(Path(dataset_path).read_text())
    if dataset.get("dataset_id") != "sun2023-dla00104-refolding-s1" or dataset.get("archive_sha256") != SHA256:
        raise ValueError("unsupported or unverified canine source manifest")
    payload = json.loads(Path(predictions_path).read_text())
    endpoint = payload.get("endpoint")
    if payload.get("species") != "canine" or endpoint not in {"dla_binding", "stable_dla_complex"}:
        raise ValueError("require a canine binding model with matching endpoint")
    model = payload.get("model", {})
    for key in ("id", "artifact_sha256", "training_data_provenance", "source_overlap_review"):
        if not isinstance(model.get(key), str) or not model[key].strip():
            raise ValueError("model provenance required: " + key)
    import re
    if not re.fullmatch(r"[0-9a-f]{64}", model["artifact_sha256"]):
        raise ValueError("model artifact SHA256 required")
    # Never trust editable outcome labels in a derived manifest.
    outcomes = [{"record_id": f"sun2023-s1-{i:02d}", "species":"canine",
                 "molecule":"DLA-88*001:04", "endpoint":endpoint, "peptide":p,
                 "label":binding_label(s,endpoint)} for i,(_,p,s) in enumerate(TABLE,1)]
    joined = validate_join(payload["rows"],outcomes)
    result = {"species":"canine", "endpoint":endpoint, "model":model, "metrics":metrics(joined),
              "prediction_file_sha256":file_hash(predictions_path), "dataset_archive_sha256":SHA256,
              "status":"retrospective binding-component test; outcomes already inspected",
              "independence":"operator declaration only; training data must be independently audited",
              "clinical_validation":False,"cancer_t_cell_validation":False,
              "limitations":["One allele, 18 preselected peptides, mostly viral; no predicted-negative selection panel.",
                             "Binding and stable-complex formation are different endpoints."]}
    write_new(output,result)
    return result
