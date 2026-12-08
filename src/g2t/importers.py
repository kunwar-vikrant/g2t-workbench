from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from .contracts import ValidationError, load_json, object_value
from .models import Candidate, CaseMetadata, NUMERIC_FIELDS
from .validation import validate_payload


HCC_TSV_SHA256 = "613329deafd16cd22c7285941cac9d0148476f93e8eada8bc70f08d0b9cd830f"
HCC_METRICS_SHA256 = "e0b505d6754ead072403fe47633fb1f6f47be3c81a222560966662276c16b986"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _number(value: str | None, *, field: str, maximum: float | None = None) -> float | None:
    if value is None or value.strip() in {"", "NA", "None", "X", "."}:
        return None
    try:
        result = float(value)
    except ValueError as exc:
        raise ValidationError(f"{field}: invalid numeric source value") from exc
    if not math.isfinite(result) or result < 0 or (maximum is not None and result > maximum):
        raise ValidationError(f"{field}: invalid numeric source range")
    return result


def _positive(value: Any, name: str) -> float:
    if type(value) not in (int, float):
        raise ValidationError(f"{name} must be a positive finite number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValidationError(f"{name} must be a positive finite number") from exc
    if not math.isfinite(result) or result <= 0:
        raise ValidationError(f"{name} must be a positive finite number")
    return result


def _saturating(value: float | None, reference: float) -> float | None:
    return None if value is None else round(value / (value + reference), 6)


def _percentile(value: float | None, threshold: float) -> float | None:
    return None if value is None else round(1 / (1 + value / threshold), 6)


def _normalize_hla(value: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValidationError("source HLA allele is missing or invalid")
    value = value.strip().upper()
    return value if value.startswith("HLA-") else f"HLA-{value}"


def _event_type(index: str) -> str:
    for token, event in (("frameshift", "frameshift"), ("inframe", "indel"), ("indel", "indel"),
                         ("splice", "splice"), ("fusion", "fusion"), ("missense", "snv")):
        if token in index.lower():
            return event
    return "other"


def import_pvacseq_aggregated(aggregated_tsv: Path, metrics_json: Path, *,
                            case_id: str = "HCC1395-REFERENCE",
                            metadata: dict[str, Any] | None = None) -> dict[str, Any]:
    """Import source measurements; unknown biological quantities remain null.

    Only the exact pinned HCC1395 fixture can supply built-in case metadata.
    All other inputs require explicit operator-provided case metadata.
    Neither tier nor passing-peptide counts enter score features.
    """
    tsv_digest, metrics_digest = _sha256(aggregated_tsv), _sha256(metrics_json)
    pinned = tsv_digest == HCC_TSV_SHA256 and metrics_digest == HCC_METRICS_SHA256
    supplied_metadata = metadata is not None
    if metadata is None:
        if not pinned:
            raise ValidationError("unrecognized fixture: supply --manifest with explicit case metadata")
        metadata = {
            "case_id": case_id,
            "indication": "HCC1395 triple-negative breast cancer cell-line reference",
            "genome_build": "GRCh38", "matched_normal": True, "tumor_rna": True,
            "consent_code": "PUBLIC-CELL-LINE-REFERENCE", "data_class": "public_reference",
            "hla_alleles": ["HLA-A*29:02", "HLA-B*45:01", "HLA-B*82:02", "HLA-DRB1*04:05"],
        }
    metadata = dict(object_value(metadata, "case manifest"))
    metadata.setdefault("pipeline_version", "g2t-pvacseq-import-0.2")
    case = CaseMetadata.from_dict(metadata)
    metrics = object_value(load_json(metrics_json.read_text(encoding="utf-8")), "pVAC metrics")
    thresholds = {key: _positive(metrics.get(key, default), key) for key, default in (
        ("allele_expr_threshold", 2.5), ("binding_percentile_threshold", 2.0),
        ("presentation_percentile_threshold", 2.0), ("immunogenicity_percentile_threshold", 2.0),
        ("binding_threshold", 500.0))}
    use_specific = metrics.get("use_allele_specific_binding_thresholds", False)
    if type(use_specific) is not bool:
        raise ValidationError("use_allele_specific_binding_thresholds must be boolean")
    allele_thresholds = {_normalize_hla(allele): _positive(value, allele) for allele, value in
                        object_value(metrics.get("allele_specific_binding_thresholds", {}), "allele thresholds").items()}
    with aggregated_tsv.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)):
            raise ValidationError("duplicate pVACseq columns")
        if not {"ID", "Index", "Gene", "Best Peptide", "Allele", "RNA Expr", "RNA VAF", "DNA VAF"} <= set(columns):
            raise ValidationError("pVACseq aggregate report lacks required columns")
        try:
            rows = list(reader)
        except csv.Error as exc:
            raise ValidationError(f"invalid pVACseq TSV: {exc}") from exc
    if not 1 <= len(rows) <= 10000:
        raise ValidationError("pVACseq aggregate must contain 1-10000 rows")
    candidates = []
    for line, row in enumerate(rows, 2):
        if None in row or any(value is None for value in row.values()):
            raise ValidationError(f"pVACseq line {line}: inconsistent column count")
        def number(column, maximum=None):
            return _number(row.get(column), field=f"line {line} {column}", maximum=maximum)
        dna_vaf, rna_vaf = number("DNA VAF", 1), number("RNA VAF", 1)
        expression, allele_expr = number("RNA Expr"), number("Allele Expr")
        binding_ic50 = number("IC50 MT")
        binding_percentile = number("IC50 %ile MT", 100)
        presentation_percentile = number("Pres %ile MT", 100)
        immunogenicity_percentile = number("IM %ile MT", 100)
        included, passing = number("Num Included Peptides"), number("Num Passing Peptides")
        if any(x is not None and not x.is_integer() for x in (included, passing)):
            raise ValidationError(f"line {line}: peptide counts must be integers")
        if included is not None and passing is not None and passing > included:
            raise ValidationError(f"line {line}: passing count exceeds included count")
        hla = _normalize_hla(row["Allele"])
        binding_threshold = (allele_thresholds.get(hla, thresholds["binding_threshold"])
                             if use_specific else thresholds["binding_threshold"])
        binding = None if binding_ic50 is None else round(binding_threshold / (binding_threshold + binding_ic50), 6)
        presentation = _percentile(presentation_percentile, thresholds["presentation_percentile_threshold"])
        binding_values = [x for x in (binding, _percentile(binding_percentile, thresholds["binding_percentile_threshold"])) if x is not None]
        binding = min(binding_values) if binding_values else None
        is_class_ii = hla.startswith(("HLA-DR", "HLA-DQ", "HLA-DP"))
        candidate = {name: None for name in NUMERIC_FIELDS}
        candidate.update({
            "candidate_id": row["ID"], "gene": row["Gene"], "event_type": _event_type(row["Index"]),
            "protein_change": row.get("AA Change") or "", "peptide": row["Best Peptide"] or None,
            "hla_alleles": [hla], "tumor_clones": [],
            "rna_expression": _saturating(expression, thresholds["allele_expr_threshold"]),
            "mutant_allele_expression": _saturating(allele_expr, thresholds["allele_expr_threshold"]),
            "mhc2_presentation" if is_class_ii else "mhc1_presentation": presentation,
            "mhc2_binding" if is_class_ii else "mhc1_binding": binding,
            "immunogenicity": _percentile(immunogenicity_percentile, thresholds["immunogenicity_percentile_threshold"]),
        })
        required = set(NUMERIC_FIELDS) - ({"mhc1_presentation", "mhc1_binding"} if is_class_ii else {"mhc2_presentation", "mhc2_binding"})
        candidate["annotations"] = {
            "source": "pVACseq combined aggregate", "source_id": row["Index"],
            "external_reference_tier": row.get("Tier"), "external_evaluation": row.get("Evaluation"),
            "missing_features": sorted(name for name in required if candidate[name] is None),
            "feature_mapping": "g2t-pvacseq-import-0.2; uncalibrated monotonic transforms",
            "raw": {"dna_vaf": dna_vaf, "rna_vaf": rna_vaf, "rna_expression": expression,
                    "allele_expression": allele_expr, "binding_ic50_mt": binding_ic50,
                    "binding_threshold": binding_threshold, "binding_percentile_mt": binding_percentile,
                    "presentation_percentile_mt": presentation_percentile,
                    "presentation_percentile_wt": number("Pres %ile WT", 100),
                    "immunogenicity_percentile_mt": immunogenicity_percentile,
                    "num_included_peptides": included, "num_passing_peptides": passing},
        }
        candidates.append(candidate)
    validate_payload(case, [Candidate.from_dict(item) for item in candidates])
    return {"case": metadata, "candidates": candidates, "source_provenance": {
        "aggregated_tsv": str(aggregated_tsv), "aggregated_tsv_digest": tsv_digest,
        "metrics_json": str(metrics_json), "metrics_json_digest": metrics_digest,
        "row_count": len(rows), "source_thresholds": thresholds,
        "use_allele_specific_binding_thresholds": use_specific,
        "pinned_hcc1395_fixture": pinned,
        "case_metadata_origin": "operator manifest" if supplied_metadata else "pinned reference fixture",
        "validation_role": "development; HCC1395 was inspected during adapter development" if pinned else "unspecified",
    }}
