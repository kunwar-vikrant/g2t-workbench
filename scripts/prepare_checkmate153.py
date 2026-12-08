"""Inventory CheckMate 153 tumor RNA and recover EL ranks without reading assay calls."""

import argparse
from collections import Counter, defaultdict
import math
import re
from statistics import median
import subprocess
import time

from openpyxl import load_workbook

from rerun_public_neostim_full import CONTROL, predict_batch
from run_public_neostim import ROOT, SITE, compare


WORK = ROOT / "work/checkmate153"
OUTPUT = ROOT / "outputs/checkmate153_20261124"
RANKS = OUTPUT / "el_ranks.json"
METHOD = "IEDB NetMHCpan 4.1 EL"
SOURCES = {
    "alban-table1.xlsx": "a055b38e7003a21688db89e4bd375eb6a611c6b95a22d39de320c2806238c5b6",
    "alban-table2.xlsx": "2d3c5293220bc2e4398c919a32126059a84c8d9d1a1cdf7383ef7ecb3add9c36",
}
RNA_SAMPLE = re.compile(r"Pt(\d+)_(pre|on)(?:_rna)?", re.IGNORECASE)
PEPTIDE = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{8,12}")
HLA = re.compile(r"(?:HLA-)?([ABC])\*?(\d\d):?(\d\d)", re.ASCII)


def normalize_hla(value):
    # Seven published assay cells carry a trailing mojibake space marker.
    match = HLA.fullmatch(str(value).removesuffix("¬†").strip())
    if match is None:
        raise ValueError("Invalid or ambiguous published class I allele")
    return "HLA-{}*{}:{}".format(*match.groups())


def source():
    for name, digest in SOURCES.items():
        if compare.digest(WORK / name) != digest:
            raise ValueError(f"Unexpected workbook revision: {name}")
    candidates = set()
    published_scores = defaultdict(set)
    workbook = load_workbook(WORK / "alban-table2.xlsx", read_only=True, data_only=True)
    try:
        rows = workbook["maf"].iter_rows(max_col=74, values_only=True)
        header = next(rows)
        fields = ("patient", "MT.Peptide.x", "MT.Peptide.y", "HLA", "MT.Allele", "MT.Score", "Idx")
        columns = [header.index(field) for field in fields]
        for row in rows:
            patient, mutant, peptide, hla, predicted_hla, score, index = (row[i] for i in columns)
            if not PEPTIDE.fullmatch(str(peptide)):
                continue
            match = re.fullmatch(r"Pt(\d+)", str(patient), re.IGNORECASE)
            if match is None or mutant != peptide or str(index) in {"None", "NA"}:
                raise ValueError("Ambiguous assay peptide or patient")
            hla = normalize_hla(hla)
            candidates.add((match[1], peptide, hla))
            if hla == normalize_hla(predicted_hla) and type(score) in (int, float) and math.isfinite(score):
                published_scores[peptide, hla].add(score)
    finally:
        workbook.close()
    return candidates, published_scores


def coverage(candidates):
    counts = Counter(patient for patient, _, _ in candidates)
    meta = compare.load(WORK / "ega_public_rnaseq_samples.json")
    archived = [RNA_SAMPLE.fullmatch(row["title"]) for row in meta]
    if any(match is None for match in archived):
        raise ValueError("Unexpected RNA archive sample alias")
    archived = {(match[1], match[2]) for match in archived}
    if len(archived) != len(meta):
        raise ValueError("Ambiguous archived RNA sample identity")
    workbook = load_workbook(WORK / "alban-table1.xlsx", read_only=True, data_only=True)
    try:
        public = {match.groups() for text in next(workbook["CountTableBMS153"].values)[1:]
                  if (match := RNA_SAMPLE.fullmatch(str(text)))}
        qc = {match.groups() for (text,) in workbook["BMS153_RNAseqQC"].iter_rows(
            min_row=2, max_col=1, values_only=True) if (match := RNA_SAMPLE.fullmatch(str(text)))}
    finally:
        workbook.close()
    archived_patients = {p for p, _ in archived}

    def summarize(specimens):
        eligible = {p for p, _ in specimens if p in counts and counts[p] >= 10}
        return {
            "listed_samples": len(specimens),
            "assay_patients_with_at_least_ten_candidate_keys": len(eligible),
            "of_those_with_pretreatment_sample": len(eligible & {p for p, t in specimens if t == "pre"}),
            "of_those_with_on_treatment_sample": len(eligible & {p for p, t in specimens if t == "on"}),
        }

    return {
        "assay_patients": len(counts),
        "assay_patients_with_at_least_ten_candidate_keys": sum(n >= 10 for n in counts.values()),
        "patient_peptide_hla_keys": len(candidates),
        "public_raw_counts": summarize(public),
        "controlled_raw_rna_metadata": summarize(archived),
        "public_rnaseq_qc_metadata": summarize(qc),
        "archive_or_qc_metadata": summarize(archived | qc),
        "qc_rows_for_assay_patients_entirely_absent_from_archive": summarize(
            {(p, t) for p, t in qc if p in counts and p not in archived_patients}
        ),
    }


def regenerate(candidates, published_scores):
    peptide, hla, expected = CONTROL
    control, control_receipt = predict_batch(hla, [peptide])
    if control != {peptide: expected}:
        raise ValueError(f"IEDB control did not reproduce: {control_receipt}")
    batch_dir = WORK / "el_batches"
    batch_dir.mkdir(exist_ok=True)
    groups = defaultdict(set)
    for _, peptide, hla in candidates:
        groups[hla, len(peptide)].add(peptide)
    ranks = {}
    receipts = {}
    for (hla, length), peptides in sorted(groups.items()):
        peptides = sorted(peptides)
        for offset in range(0, len(peptides), 48):
            batch = peptides[offset:offset + 48]
            label = f"{hla.translate(str.maketrans('*:', '__'))}_{length}_{offset}"
            path = batch_dir / f"{label}.json"
            if not path.exists():
                values, receipt = predict_batch(hla, batch)
                if values is None:
                    raise RuntimeError(f"IEDB request for {label} failed: {receipt}")
                compare.atomic_json(path, {"method": METHOD, "hla": hla, "receipt": receipt, "ranks": values})
                print(f"Verified {len(batch)} EL ranks in {label}", flush=True)
                time.sleep(0.55)
            record = compare.load(path)
            if (record["method"] != METHOD or record["hla"] != hla
                    or record["receipt"]["http_status"] != 200 or set(record["ranks"]) != set(batch)):
                raise ValueError(f"Unexpected rank batch: {label}")
            receipts[label] = record["receipt"]
            for peptide, rank in record["ranks"].items():
                ranks[peptide, hla] = compare.number(rank, 0, 100, "EL percentile")
    if ranks.keys() != {(p, h) for _, p, h in candidates}:
        raise ValueError("Incomplete coverage of published assay peptide–HLA pairs")
    comparable = [(ranks[key], score) for key, scores in published_scores.items() for score in scores]
    compare.atomic_json(RANKS, {
        "source_workbook_sha256": SOURCES["alban-table2.xlsx"],
        "method": METHOD,
        "endpoint": SITE,
        "control": {**control_receipt, "percentile": expected},
        "batches": receipts,
        "published_score_audit": {
            "same_peptide_and_hla_scores_compared": len(comparable),
            "match_within_0.001_percentile": sum(abs(old - new) <= .001 for new, old in comparable),
            "median_absolute_difference_percentile": median(abs(old - new) for new, old in comparable),
        },
        "ranks": [{"peptide": p, "hla": h, "el_percentile": rank} for (p, h), rank in sorted(ranks.items())],
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("coverage", "ranks"))
    args = parser.parse_args()
    candidates, scores = source()
    if args.step == "coverage":
        print(coverage(candidates))
    else:
        try:
            regenerate(candidates, scores)
        except subprocess.CalledProcessError as exc:
            raise SystemExit(f"IEDB transport request failed (curl exit {exc.returncode})") from None


if __name__ == "__main__":
    main()
