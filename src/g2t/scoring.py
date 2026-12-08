from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .evidence import CASE_EVIDENCE, verify_record
from .models import NUMERIC_FIELDS, Candidate, CandidateScore, CaseMetadata, ScoreComponent


@dataclass(frozen=True)
class ScoringPolicy:
    policy_id: str = "g2t-research-policy-0.2"
    min_variant_confidence: float = 0.70
    min_rna_expression: float = 0.20
    min_tumor_specificity: float = 0.60
    min_normal_tissue_safety: float = 0.70
    max_self_similarity_risk: float = 0.30
    max_uncertainty: float = 0.60


DEFAULT_POLICY = ScoringPolicy()
PENALTY_WEIGHTS = {"uncertainty": 0.16, "escape_risk": 0.10, "self_similarity_risk": 0.14}


def _clamp(value: float) -> float:
    return round(max(0.0, min(1.0, value)), 6)


def _component_values(candidate: Candidate) -> tuple[ScoreComponent, ...]:
    # Missing values remain null in the record. Their positive score contribution
    # is zero; this is a ranking convention, never an estimated measurement.
    def value(name):
        number = getattr(candidate, name)
        return 0.0 if number is None else number
    evidence = (
        0.45 * value("variant_confidence")
        + 0.30 * value("rna_expression")
        + 0.25 * value("mutant_allele_expression")
    )
    classes = hla_classes(candidate)
    class1 = 0.4 * value("mhc1_binding") + 0.6 * value("mhc1_presentation")
    class2 = 0.4 * value("mhc2_binding") + 0.6 * value("mhc2_presentation")
    presentation = (0.60 * class1 + 0.40 * class2 if classes == {1, 2} else class2 if classes == {2} else class1)
    tumor_coverage = 0.55 * value("cancer_cell_fraction") + 0.45 * value("clonal_prevalence")
    biological_value = 0.55 * value("immunogenicity") + 0.45 * value("essentiality")
    safety = 0.55 * value("tumor_specificity") + 0.45 * value("normal_tissue_safety")
    translation = 0.60 * value("evidence_strength") + 0.40 * value("manufacturability")

    return (
        ScoreComponent("molecular_evidence", _clamp(evidence), 0.22),
        ScoreComponent("presentation", _clamp(presentation), 0.20),
        ScoreComponent("tumor_coverage", _clamp(tumor_coverage), 0.18),
        ScoreComponent("biological_value", _clamp(biological_value), 0.16),
        ScoreComponent("safety", _clamp(safety), 0.16),
        ScoreComponent("translation", _clamp(translation), 0.08),
    )


def hla_classes(candidate: Candidate) -> set[int]:
    return {2 if allele.startswith(("HLA-DR", "HLA-DQ", "HLA-DP")) else 1 for allele in candidate.hla_alleles}


def required_features(candidate: Candidate) -> set[str]:
    required = set(NUMERIC_FIELDS) - {"mhc1_presentation", "mhc2_presentation", "mhc1_binding", "mhc2_binding"}
    for number in hla_classes(candidate):
        required.add(f"mhc{number}_presentation")
        required.add(f"mhc{number}_binding")
    return required


def _gate_failures(candidate: Candidate, policy: ScoringPolicy) -> tuple[str, ...]:
    failures: list[str] = []
    checks = (
        (candidate.variant_confidence is not None and candidate.variant_confidence < policy.min_variant_confidence, "variant confidence below policy"),
        (candidate.rna_expression is not None and candidate.rna_expression < policy.min_rna_expression, "insufficient tumor RNA expression"),
        (candidate.tumor_specificity is not None and candidate.tumor_specificity < policy.min_tumor_specificity, "tumor specificity below policy"),
        (candidate.normal_tissue_safety is not None and candidate.normal_tissue_safety < policy.min_normal_tissue_safety, "normal-tissue safety below policy"),
        (candidate.self_similarity_risk is not None and candidate.self_similarity_risk > policy.max_self_similarity_risk, "self-similarity risk above policy"),
        (candidate.uncertainty is not None and candidate.uncertainty > policy.max_uncertainty, "uncertainty above policy"),
        (not candidate.hla_alleles, "no supported HLA allele"),
    )
    for failed, message in checks:
        if failed:
            failures.append(message)
    return tuple(failures)


def score_candidate(candidate: Candidate, policy: ScoringPolicy = DEFAULT_POLICY, *,
                    case: CaseMetadata | None = None, evidence_root: Path | None = None,
                    _evidence_cache: dict | None = None) -> CandidateScore:
    cache = {} if _evidence_cache is None else _evidence_cache
    components = _component_values(candidate)
    base = sum(item.value * item.weight for item in components)
    penalties = {
        name: round(weight * (1.0 if getattr(candidate, name) is None else getattr(candidate, name)), 6)
        for name, weight in PENALTY_WEIGHTS.items()
    }
    # A fixed affine transform preserves differences among incomplete candidates;
    # clipping negative raw scores to zero would erase their entire ranking.
    penalty_budget = sum(PENALTY_WEIGHTS.values())
    score = _clamp((base - sum(penalties.values()) + penalty_budget) / (1 + penalty_budget))
    failures = list(_gate_failures(candidate, policy))
    required = required_features(candidate)
    missing = sorted(name for name in required if getattr(candidate, name) is None)
    failures.extend(f"missing feature: {name}" for name in missing)
    if candidate.peptide is None:
        failures.append("peptide sequence absent")
    declared = candidate.annotations.get("missing_features", [])
    if declared:
        failures.append("source declares missing evidence: " + ", ".join(declared))
    verified = 0
    if case is None:
        failures.append("case evidence context absent")
    else:
        if case.data_class == "synthetic":
            failures.append("synthetic case: demonstration only")
        for name in CASE_EVIDENCE:
            feature_value = getattr(case, name)
            if isinstance(feature_value, tuple):
                feature_value = list(feature_value)
            reason = verify_record(case.evidence.get(name), feature=name, value=feature_value,
                                   case_id=case.case_id, candidate_id=None, root=evidence_root, cache=cache)
            if reason:
                failures.append(f"case evidence {name}: {reason}")
        for name in sorted(required | {"peptide"}):
            reason = verify_record(candidate.evidence.get(name), feature=name, value=getattr(candidate, name),
                                   case_id=case.case_id, candidate_id=candidate.candidate_id, root=evidence_root, cache=cache)
            if reason:
                failures.append(f"candidate evidence {name}: {reason}")
            elif getattr(candidate, name) is not None:
                verified += 1

    rationale = [
        f"strongest component: {max(components, key=lambda item: item.value).name}",
        f"weakest component: {min(components, key=lambda item: item.value).name}",
    ]
    if candidate.clonal_prevalence is not None and candidate.clonal_prevalence >= 0.80:
        rationale.append("high clonal prevalence")
    if candidate.mhc1_presentation is not None and candidate.mhc2_presentation is not None and candidate.mhc1_presentation >= 0.75 and candidate.mhc2_presentation >= 0.60:
        rationale.append("supports both HLA class I and II presentation")
    if failures:
        rationale.append("excluded by one or more safety/evidence gates")

    return CandidateScore(
        candidate=candidate,
        score=score,
        eligible=not failures,
        components=components,
        penalties=penalties,
        gate_failures=tuple(failures),
        rationale=tuple(rationale),
        missing_features=tuple(missing),
        evidence_coverage=round(verified / (len(required) + 1), 6),
    )


def score_candidates(candidates: list[Candidate], policy: ScoringPolicy = DEFAULT_POLICY, *,
                     case: CaseMetadata | None = None, evidence_root: Path | None = None) -> list[CandidateScore]:
    cache = {}
    return sorted(
        (score_candidate(candidate, policy, case=case, evidence_root=evidence_root, _evidence_cache=cache) for candidate in candidates),
        key=lambda result: (not result.eligible, -result.score, result.candidate.candidate_id),
    )
