from __future__ import annotations

from .models import CandidateScore, Portfolio


def build_portfolio(scores: list[CandidateScore], max_candidates: int = 10) -> Portfolio:
    if type(max_candidates) is not int or not 1 <= max_candidates <= 100:
        raise ValueError("max_candidates must be an integer between 1 and 100")

    remaining = [result for result in scores if result.eligible]
    selected: list[CandidateScore] = []
    covered_hla: set[str] = set()
    covered_clones: set[str] = set()
    covered_events: set[str] = set()
    covered_genes: set[str] = set()
    trace: list[dict[str, object]] = []

    while remaining and len(selected) < max_candidates:
        choices: list[tuple[float, CandidateScore, dict[str, float]]] = []
        for result in remaining:
            candidate = result.candidate
            bonuses = {
                "new_hla": 0.035 * len(set(candidate.hla_alleles) - covered_hla),
                "new_clones": 0.050 * len(set(candidate.tumor_clones) - covered_clones),
                "new_event_type": 0.025 if candidate.event_type not in covered_events else 0.0,
                "gene_redundancy": -0.060 if candidate.gene in covered_genes else 0.0,
            }
            marginal = result.score + sum(bonuses.values())
            choices.append((marginal, result, bonuses))

        marginal, winner, bonuses = min(choices, key=lambda item: (-item[0], -item[1].score, item[1].candidate.candidate_id))
        selected.append(winner)
        remaining.remove(winner)
        covered_hla.update(winner.candidate.hla_alleles)
        covered_clones.update(winner.candidate.tumor_clones)
        covered_events.add(winner.candidate.event_type)
        covered_genes.add(winner.candidate.gene)
        trace.append(
            {
                "candidate_id": winner.candidate.candidate_id,
                "base_score": winner.score,
                "marginal_score": round(marginal, 6),
                "bonuses": bonuses,
            }
        )

    aggregate = sum(item.score for item in selected)
    if selected:
        aggregate /= len(selected)

    return Portfolio(
        selected_ids=tuple(item.candidate.candidate_id for item in selected),
        aggregate_score=round(aggregate, 6),
        hla_coverage=tuple(sorted(covered_hla)),
        clone_coverage=tuple(sorted(covered_clones)),
        event_type_coverage=tuple(sorted(covered_events)),
        selection_trace=tuple(trace),
    )
