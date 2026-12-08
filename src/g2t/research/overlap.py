from __future__ import annotations

from collections import defaultdict


class SequenceIndex:
    """Exact and same-length single-substitution lookup, independent of labels.

    I/L equivalence and single-residue deletion/insertion matches are reported
    separately. Sequence similarity is an overlap warning, not a safety assay.
    """
    def __init__(self, rows: list[dict]):
        self.exact, self.masked, self.deleted, self.il = (defaultdict(set) for _ in range(4))
        for index, row in enumerate(rows):
            peptide = row["peptide"]
            self.exact[peptide].add(index)
            self.il[peptide.replace("I", "L")].add(index)
            for position in range(len(peptide)):
                self.masked[(len(peptide), peptide[:position] + "*" + peptide[position+1:])].add(index)
                self.deleted[peptide[:position] + peptide[position+1:]].add(index)

    def matches(self, peptide: str) -> dict[str, set[int]]:
        exact = self.exact.get(peptide, set())
        hamming = set()
        indel = set(self.deleted.get(peptide, set()))
        for position in range(len(peptide)):
            hamming.update(self.masked.get((len(peptide), peptide[:position] + "*" + peptide[position+1:]), set()))
            indel.update(self.exact.get(peptide[:position] + peptide[position+1:], set()))
        return {"exact": set(exact), "single_substitution": hamming - exact,
                "single_indel": indel - exact,
                "il_equivalent": set(self.il.get(peptide.replace("I", "L"), set())) - exact}


def subject_key(document: dict, row: dict, aliases: dict | None = None) -> str:
    raw = document["subject_namespace"] + ":" + row["subject_id"]
    return (aliases or {}).get(raw, raw)


def rows_with_context(document: dict, aliases: dict | None = None) -> list[dict]:
    return [{**row, "dataset_id": document["dataset_id"], "study_id": document["study_id"],
             "subject_key": subject_key(document, row, aliases)} for row in document["records"]]


def audit_overlap(left: dict, right: dict, *, aliases: dict | None = None) -> dict:
    a, b = rows_with_context(left, aliases), rows_with_context(right, aliases)
    index = SequenceIndex(a)
    subjects = {r["subject_key"] for r in a}
    counts = defaultdict(int, {name: 0 for name in (
        "subject_overlap_records", "exact_right_records", "single_substitution_right_records",
        "single_indel_right_records", "il_equivalent_right_records", "exact_sequence_and_hla_right_records",
        "cross_unit_contained_sequence_right_records")})
    examples = []
    for row in b:
        matches = index.matches(row["peptide"])
        flags = []
        if row["subject_key"] in subjects:
            counts["subject_overlap_records"] += 1
            flags.append("subject")
        for name, indices in matches.items():
            if indices:
                counts[name + "_right_records"] += 1
                flags.append(name)
        if row["hla_allele"] is not None and any(a[i]["hla_allele"] == row["hla_allele"] for i in matches["exact"]):
            counts["exact_sequence_and_hla_right_records"] += 1
        if left["unit"] != right["unit"] and any(
            row["peptide"] in seq or seq in row["peptide"] for seq in index.exact):
            counts["cross_unit_contained_sequence_right_records"] += 1
            flags.append("cross_unit_containment")
        if flags and len(examples) < 20:
            examples.append({"right_record_id": row["record_id"], "flags": flags,
                             "matching_left_record_ids": sorted({a[i]["record_id"] for ids in matches.values() for i in ids})[:5]})
    return {"left_dataset": left["dataset_id"], "right_dataset": right["dataset_id"],
            "left_records": len(a), "right_records": len(b),
            "same_study": left["study_id"] == right["study_id"],
            "same_source_artifact": left["source"]["sha256"] == right["source"]["sha256"],
            "patient_identity_resolution": "shared namespace/declared aliases" if left["subject_namespace"] == right["subject_namespace"] else "cross-study identities not fully resolved; sequence matching cannot establish patient independence",
            "counts": dict(counts), "examples": examples,
            "upstream_predictor_training_overlap": [left["upstream_predictor"]["training_overlap"], right["upstream_predictor"]["training_overlap"]],
            "scope": "known identity and sequence overlap; absence of a match does not prove independence"}


def purge_training(training: list[dict], reference: list[dict], *, near: bool = True) -> tuple[list[dict], dict]:
    index = SequenceIndex(reference)
    subjects = {r["subject_key"] for r in reference}
    kept, excluded, counts = [], [], defaultdict(int)
    for row in training:
        matches = index.matches(row["peptide"])
        reasons = []
        if row["subject_key"] in subjects:
            reasons.append("subject")
        if matches["exact"]:
            reasons.append("exact_sequence")
        if near:
            for key in ("single_substitution", "single_indel", "il_equivalent"):
                if matches[key]:
                    reasons.append(key)
        if reasons:
            excluded.append({"dataset_id": row.get("dataset_id"), "record_id": row["record_id"], "reasons": reasons})
            for reason in reasons:
                counts[reason] += 1
        else:
            kept.append(row)
    return kept, {"input_records": len(training), "retained_records": len(kept),
                  "excluded_records": len(excluded), "reason_counts": dict(counts), "exclusions": excluded}


def deduplicate(rows: list[dict]) -> tuple[list[dict], list[str]]:
    from .registry import digest
    seen, kept, duplicates = {}, [], []
    for row in sorted(rows, key=lambda r: (r.get("dataset_id", ""), r["record_id"])):
        key = (row["subject_key"], row["peptide"], row["hla_allele"], row["assay_context"])
        signature = digest({"features": row["features"], "label": row["label"]})
        if key in seen:
            if seen[key] != signature:
                from ..contracts import ValidationError
                raise ValidationError("ambiguous duplicate assay unit with differing features or outcomes")
            duplicates.append(row["record_id"])
        else:
            seen[key] = signature
            kept.append(row)
    return kept, duplicates
