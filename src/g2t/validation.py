from __future__ import annotations

import re

from .contracts import ValidationError
from .models import ALLOWED_EVENT_TYPES, NUMERIC_FIELDS, Candidate, CaseMetadata


_CASE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{2,63}$")
_HLA_RE = re.compile(r"^HLA-(?:A|B|C|DRB[1345]|DPA1|DPB1|DQA1|DQB1)\*[0-9]{2,3}:[0-9]{2,3}(?::[0-9]{2,3})?$" )


def validate_case(case: CaseMetadata) -> list[str]:
    errors: list[str] = []
    if not _CASE_ID_RE.fullmatch(case.case_id):
        errors.append("case_id must be a pseudonymous 3-64 character identifier")
    if not case.indication.strip():
        errors.append("indication is required")
    if case.genome_build not in {"GRCh38", "T2T-CHM13", "HPRC"}:
        errors.append("genome_build must be GRCh38, T2T-CHM13, or HPRC")
    if not case.matched_normal:
        errors.append("matched normal DNA is required for the cancer-vaccine workflow")
    if not case.tumor_rna:
        errors.append("tumor RNA evidence is required for candidate eligibility")
    if not case.consent_code.strip():
        errors.append("consent_code is required")
    if not case.hla_alleles:
        errors.append("at least one HLA allele is required")
    invalid_hla = [allele for allele in case.hla_alleles if not _HLA_RE.fullmatch(allele)]
    if invalid_hla:
        errors.append(f"invalid HLA allele syntax: {', '.join(invalid_hla)}")
    if case.data_class not in {"research", "public_reference", "synthetic"}:
        errors.append("data_class must be research, public_reference, or synthetic")
    for name, evidence in case.evidence.items():
        if name not in {"matched_normal", "tumor_rna", "genome_build", "hla_alleles", "consent_code"}:
            errors.append(f"unsupported case evidence feature: {name}")
        errors.extend(validate_evidence(evidence, name))
    return errors


def validate_candidate(candidate: Candidate, case: CaseMetadata) -> list[str]:
    errors: list[str] = []
    if not candidate.candidate_id.strip():
        errors.append("candidate_id is required")
    if not candidate.gene.strip():
        errors.append("gene is required")
    if candidate.event_type not in ALLOWED_EVENT_TYPES:
        errors.append(f"event_type {candidate.event_type!r} is not supported")
    if any(not _HLA_RE.fullmatch(allele) for allele in candidate.hla_alleles):
        errors.append("candidate HLA must use supported classical loci and canonical high-resolution syntax")

    if candidate.peptide is not None and not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{8,30}", candidate.peptide):
        errors.append("peptide must contain 8-30 canonical amino acids")
    for name, evidence in candidate.evidence.items():
        if name not in set(NUMERIC_FIELDS) | {"peptide"}:
            errors.append(f"unsupported candidate evidence feature: {name}")
        errors.extend(validate_evidence(evidence, name))
    missing = candidate.annotations.get("missing_features", [])
    if not isinstance(missing, list) or any(not isinstance(item, str) for item in missing):
        errors.append("annotations.missing_features must be an array of strings")

    unknown_hla = sorted(set(candidate.hla_alleles) - set(case.hla_alleles))
    if unknown_hla:
        errors.append(f"candidate references HLA alleles absent from case: {', '.join(unknown_hla)}")
    return errors


def validate_evidence(evidence, feature: str) -> list[str]:
    errors = []
    if evidence.kind not in {"prediction", "measurement", "review", "synthetic"}:
        errors.append(f"{feature}: unsupported evidence kind")
    if not re.fullmatch(r"[0-9a-f]{64}", evidence.artifact_sha256):
        errors.append(f"{feature}: artifact_sha256 must be a lowercase SHA-256 digest")
    return errors


def validate_payload(case: CaseMetadata, candidates: list[Candidate]) -> None:
    errors = validate_case(case)
    if not candidates:
        errors.append("at least one candidate is required")

    seen: set[str] = set()
    for index, candidate in enumerate(candidates):
        for error in validate_candidate(candidate, case):
            errors.append(f"candidates[{index}]: {error}")
        if candidate.candidate_id in seen:
            errors.append(f"duplicate candidate_id: {candidate.candidate_id}")
        seen.add(candidate.candidate_id)

    if errors:
        raise ValidationError("; ".join(errors))
