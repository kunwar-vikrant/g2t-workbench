from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

from .contracts import bool_value, known_keys, object_value, strings_value, text_value, unit_value


NUMERIC_FIELDS = (
    "variant_confidence", "rna_expression", "mutant_allele_expression",
    "cancer_cell_fraction", "clonal_prevalence", "mhc1_binding", "mhc2_binding", "mhc1_presentation", "mhc2_presentation",
    "immunogenicity", "tumor_specificity", "normal_tissue_safety", "essentiality",
    "evidence_strength", "manufacturability", "self_similarity_risk", "escape_risk", "uncertainty",
)


@dataclass(frozen=True)
class Evidence:
    kind: str
    source: str
    method: str
    version: str
    artifact_sha256: str
    calibration_id: str = ""

    @classmethod
    def from_dict(cls, value: Any) -> "Evidence":
        data = object_value(value, "evidence record")
        known_keys(data, {"kind", "source", "method", "version", "artifact_sha256", "calibration_id"}, "evidence record")
        return cls(**{name: text_value(data.get(name), f"evidence.{name}")
                      for name in ("kind", "source", "method", "version", "artifact_sha256")},
                   calibration_id=text_value(data.get("calibration_id", ""), "evidence.calibration_id", empty=True))


def evidence_values(value: Any) -> dict[str, Evidence]:
    data = object_value(value, "evidence")
    return {name: Evidence.from_dict(record) for name, record in data.items()}


ALLOWED_EVENT_TYPES = {
    "snv",
    "indel",
    "frameshift",
    "fusion",
    "splice",
    "structural_variant",
    "viral",
    "other",
}


@dataclass(frozen=True)
class CaseMetadata:
    case_id: str
    indication: str
    genome_build: str
    matched_normal: bool
    tumor_rna: bool
    consent_code: str
    hla_alleles: tuple[str, ...]
    pipeline_version: str = "g2t-0.2"
    data_class: str = "research"
    evidence: dict[str, Evidence] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "CaseMetadata":
        data = object_value(data, "case")
        known_keys(data, {"case_id", "indication", "genome_build", "matched_normal", "tumor_rna",
                          "consent_code", "hla_alleles", "pipeline_version", "data_class", "evidence"}, "case")
        return cls(
            case_id=text_value(data.get("case_id"), "case_id"),
            indication=text_value(data.get("indication"), "indication"),
            genome_build=text_value(data.get("genome_build"), "genome_build"),
            matched_normal=bool_value(data.get("matched_normal"), "matched_normal"),
            tumor_rna=bool_value(data.get("tumor_rna"), "tumor_rna"),
            consent_code=text_value(data.get("consent_code"), "consent_code"),
            hla_alleles=strings_value(data.get("hla_alleles"), "hla_alleles"),
            pipeline_version=text_value(data.get("pipeline_version", "g2t-0.2"), "pipeline_version"),
            data_class=text_value(data.get("data_class", "research"), "data_class"),
            evidence=evidence_values(data.get("evidence", {})),
        )


@dataclass(frozen=True)
class Candidate:
    candidate_id: str
    gene: str
    event_type: str
    protein_change: str
    peptide: str | None
    hla_alleles: tuple[str, ...]
    tumor_clones: tuple[str, ...]
    variant_confidence: float | None
    rna_expression: float | None
    mutant_allele_expression: float | None
    cancer_cell_fraction: float | None
    clonal_prevalence: float | None
    mhc1_presentation: float | None
    mhc2_presentation: float | None
    mhc1_binding: float | None
    mhc2_binding: float | None
    immunogenicity: float | None
    tumor_specificity: float | None
    normal_tissue_safety: float | None
    essentiality: float | None
    evidence_strength: float | None
    manufacturability: float | None
    self_similarity_risk: float | None
    escape_risk: float | None
    uncertainty: float | None
    annotations: dict[str, Any] = field(default_factory=dict)
    evidence: dict[str, Evidence] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "Candidate":
        data = object_value(data, "candidate")
        known_keys(data, set(NUMERIC_FIELDS) | {"candidate_id", "gene", "event_type", "protein_change",
                    "peptide", "hla_alleles", "tumor_clones", "annotations", "evidence"}, "candidate")
        missing = set(NUMERIC_FIELDS) - data.keys()
        if missing:
            from .contracts import ValidationError
            raise ValidationError("missing feature fields; use null for unknown values: " + ", ".join(sorted(missing)))
        values = {name: unit_value(data.get(name), name) for name in NUMERIC_FIELDS}
        return cls(
            candidate_id=text_value(data.get("candidate_id"), "candidate_id"),
            gene=text_value(data.get("gene"), "gene"),
            event_type=text_value(data.get("event_type"), "event_type"),
            protein_change=text_value(data.get("protein_change", ""), "protein_change", empty=True),
            peptide=None if data.get("peptide") is None else text_value(data["peptide"], "peptide"),
            hla_alleles=strings_value(data.get("hla_alleles"), "candidate.hla_alleles"),
            tumor_clones=strings_value(data.get("tumor_clones", []), "tumor_clones"),
            annotations=object_value(data.get("annotations", {}), "annotations"),
            evidence=evidence_values(data.get("evidence", {})),
            **values,
        )


@dataclass(frozen=True)
class ScoreComponent:
    name: str
    value: float
    weight: float


@dataclass(frozen=True)
class CandidateScore:
    candidate: Candidate
    score: float
    eligible: bool
    components: tuple[ScoreComponent, ...]
    penalties: dict[str, float]
    gate_failures: tuple[str, ...]
    rationale: tuple[str, ...]
    missing_features: tuple[str, ...] = ()
    evidence_coverage: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["candidate"] = asdict(self.candidate)
        return payload


@dataclass(frozen=True)
class Portfolio:
    selected_ids: tuple[str, ...]
    aggregate_score: float
    hla_coverage: tuple[str, ...]
    clone_coverage: tuple[str, ...]
    event_type_coverage: tuple[str, ...]
    selection_trace: tuple[dict[str, Any], ...]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
