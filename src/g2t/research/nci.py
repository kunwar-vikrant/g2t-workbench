"""Pinned Gartner NCI mutation-window data; no inferred peptide/HLA measurements."""
from __future__ import annotations

import csv
import hashlib
import math
from pathlib import Path

from ..contracts import ValidationError
from .registry import FEATURES, file_digest

SOURCES = {
    "development": ("nci-nmer-development-v2-u1", "26042741", "f3a2dedafbb24b4fc7b7fb125dad5606"),
    "sealed_test": ("nci-nmer-test-v2-u1", "26040932", "437cd447fb50c44a8c89119fa16c9c1f"),
}
EXPRESSION = "Gene Expression Decile for this sample(1=lowest expression-10=highest expression)"


def _rows(path: Path, role: str):
    if role not in SOURCES:
        raise ValidationError("NCI adapter supports development or sealed_test only")
    checksum = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    if checksum.hexdigest() != SOURCES[role][2]:
        raise ValidationError("file does not match the pinned author-provided NCI source")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from enumerate(csv.DictReader(stream, delimiter="\t"), start=2)


def _number(value: str):
    if value.strip().lower() in {"", "na", "nan", "n/a", "none", "-"}:
        return None
    number = float(value)
    if not math.isfinite(number):
        raise ValidationError("nonfinite source feature")
    return number


def _label(row):
    # '-' denotes no annotated CD8 response in this source, not proof of
    # universal non-immunogenicity or a negative clinical outcome.
    status = row["Screening Status"].strip()
    if status not in {"CD8", "-"}:
        raise ValidationError(f"unrecognized class-I screening status: {status!r}")
    return status == "CD8"


def import_nci(path: Path, role: str) -> dict:
    rows = []
    for line, row in _rows(path, role):
        features = dict.fromkeys(FEATURES)
        features.update(expression_decile=_number(row[EXPRESSION]),
                        vaf_decile=_number(row["Exome VAF Decile"]),
                        rna_variant_present=_number(row["seen in RNA (1=Yes,0=No)"]))
        rows.append({"record_id": f"nci-row-{line:06d}", "subject_id": "NCI-" + row["ID"].strip(),
                     "peptide": row["Mut Epitope"].strip(), "hla_allele": None,
                     "assay_context": "author-annotated TIL CD8 mutation-window screen; source variant=" + row["Variant key"] + "; transcript=" + row["transcript ID"],
                     "source_row": str(line), "features": features,
                     "label": None if role == "sealed_test" else _label(row)})
    methods = dict.fromkeys(FEATURES, "Not supplied in Nmer table; retained as null, never imputed as evidence.")
    methods.update(expression_decile="Source sample-relative gene expression decile (1-10), not TPM.",
                   vaf_decile="Source exome variant allele fraction decile (0-10), not clonality or RNA VAF.",
                   rna_variant_present="Source RNA variant detection flag (0/1), not depth or sample pairing QC.")
    return {"dataset_id": SOURCES[role][0], "study_id": "Gartner-NatCancer-2021",
            "subject_namespace": "NCI-Gartner-2021", "unit": "mutation_window", "endpoint": "t_cell_response",
            "assay_method": "Published TIL screening of mutation-containing constructs/long peptides; source-annotated CD8 response.",
            "label_definition": "CD8=True; '-'=False for no source-annotated CD8 recognition in this screen. Not a vaccine-response endpoint.",
            "source": {"url": "https://ndownloader.figshare.com/files/" + SOURCES[role][1],
                       "sha256": file_digest(path), "license": "CC BY 4.0; Jared Gartner, NIH Figshare", "version": "2 (2021-01-27)"},
            "feature_methods": methods,
            "upstream_predictor": {"name": "None; source expression/VAF deciles and RNA flag", "version": "source v2",
                                   "training_overlap": "No pretrained peptide predictor used. Patient identities limited to published IDs."},
            "records": rows}


def outcomes_nci(path: Path) -> list[dict]:
    return [{"record_id": f"nci-row-{line:06d}", "subject_id": "NCI-" + row["ID"].strip(),
             "peptide": row["Mut Epitope"].strip(), "label": _label(row)}
            for line, row in _rows(path, "sealed_test")]
