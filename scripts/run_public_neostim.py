"""Retrospective rehearsal using public human tumor assay data (no refit)."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import time
from urllib.parse import urlencode

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "handoff/blinded_comparison"))
import compare

WORK = ROOT / "work/public_neostim_20261124"
OUT = ROOT / "outputs/public_neostim_20261124"
SOURCE = WORK / "supplementary_data_1.xlsx"
SOURCE_HASH = "1812660e3df54ce47d18fd5983fdf489ec5b2cd9fc48ae4e09a99f0a832f7369"
SITE = "https://tools-cluster-interface.iedb.org/tools_api/mhci/"
SOURCE_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-68680-1/MediaObjects/41467_2026_68680_MOESM3_ESM.xlsx"
STUDY = "NEOSTIM-Research-Scale"
PLAN = {
    "study_id": STUDY, "mode": "retrospective_public", "species": "human", "k": 10,
    "source_doi": "10.1038/s41467-026-68680-1",
    "candidate_pool": "Published Research scale patient short peptide and best class-I allele also present in the Tetramer combinations sheet, with numeric nonnegative variant RNA TPM. Repeated wells are collapsed. If the EL service does not return a verified value, drop that unit from both arms before accessing outcomes.",
    "endpoint": "Detection of CD8 tetramer-positive T cells following in vitro stimulation, within the source study's preselected candidate panel.",
    "outcome_rule": "Published primary CD8 call for the exact nominated short peptide and HLA in any assessed well yields positive. Below detection is negative if no published CD8 response and at least one interpretable well. Unclear, untested or alternative peptide/allele calls are unresolved. Retain the least favorable difference for unresolved arm-exclusive units.",
    "rank_source": "IEDB NetMHCpan EL 4.1, exact supplied class-I allele; request uses only published tumor peptide and allele with no patient identifier.",
    "expression_source": "Source variant_rna_expression_tpm, a plausible RNA abundance input. Equivalence to provider Quantification is unestablished.",
    "overlap": "Primary published panel. Audit exact peptide overlap against v04 development, calibration and previously scored panels independently of outcomes. Donor aliases and pretrained upstream overlap are unresolved.",
    "purpose": "Exploratory only. Public outcomes are joined after local nomination freeze. Lab experimental blinding, untreated recognition, and prospective confirmation are outside this comparison.",
}


def sheet(name, max_col=None):
    if compare.digest(SOURCE) != SOURCE_HASH:
        raise ValueError("Unexpected source version")
    workbook = openpyxl.load_workbook(SOURCE, read_only=True, data_only=True)
    try:
        yield from workbook[name].iter_rows(min_row=2, max_col=max_col, values_only=True)
    finally:
        workbook.close()


def allele(value):
    if not isinstance(value, str):
        return None
    match = re.fullmatch(r"HLA-([ABC])\*?(\d{2}):(\d{2})", value.strip())
    return "HLA-{}*{}:{}".format(*match.groups()) if match else None


def unit_key(row):
    return (row[0], row[1], allele(row[8]))


def lookup_input():
    assayed = {
        (r[0], r[1], allele(r[4])) for r in sheet("Tetramer combinations", 9)
        if r[0] and r[1] and r[5] and r[6]
    }
    grouped = defaultdict(set)
    subjects = set()
    for row in sheet("Research scale", 9):
        patient, peptide, hla = unit_key(row)
        if not isinstance(patient, str) or not re.fullmatch(r"PT\d\d", patient):
            continue
        subjects.add(patient)
        expression = row[6]
        if ((patient, peptide, hla) in assayed
                and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{8,12}", peptide)
                and type(expression) in (int, float)
                and math.isfinite(expression) and expression >= 0):
            grouped[(patient, peptide, hla)].add(expression)
    if any(len(values) != 1 for values in grouped.values()):
        raise ValueError("Conflicting expression for a repeated assay unit")
    return {key: min(values) for key, values in grouped.items()}, subjects


def unit_ref(key):
    return "u_" + compare.sha(compare.canonical(key))[:32]


def predict_group(task):
    (hla, length), peptides = task
    params = urlencode({
        "method": "netmhcpan_el", "method_version": "4.1",
        "allele": hla, "length": length,
        "sequence_text": peptides[0] if len(peptides) == 1 else "\n".join(
            f">item{i}\n{p}" for i, p in enumerate(peptides, 1)
        ),
    }).encode()
    for attempt in range(3):
        try:
            request = subprocess.run(
                ["curl", "-fsS", "--max-time", "15", "--data-binary", "@-", SITE],
                input=params, capture_output=True, check=True,
            )
            body = request.stdout
            rows = list(csv.DictReader(io.StringIO(body.decode()), delimiter="\t"))
            scores = {}
            for row in rows:
                if row["allele"] != hla or int(row["length"]) != length:
                    raise ValueError("EL response differs from requested allele/length")
                rank = float(row["percentile_rank"])
                compare.number(rank, 0, 100, "el_percentile")
                peptide = row["peptide"]
                if peptide in scores:
                    raise ValueError("Duplicate predicted peptide")
                scores[peptide] = rank
            if set(scores) != set(peptides):
                raise ValueError("Missing or unexpected predicted peptide")
            return hla, scores, compare.sha(body), None
        except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
            if attempt == 2:
                message = exc.stderr.decode(errors="replace").strip() if isinstance(exc, subprocess.CalledProcessError) else type(exc).__name__
                return hla, {}, None, message
            time.sleep(attempt + 1)


def fetch_ranks():
    values, _ = lookup_input()
    grouped = defaultdict(set)
    for _, peptide, hla in values:
        grouped[(hla, len(peptide))].add(peptide)
    features = {}
    receipts, unavailable = {}, {}
    tasks = [(pair, sorted(peptides)) for pair, peptides in sorted(grouped.items())]
    with ThreadPoolExecutor(max_workers=4) as executor:
        for task, (hla, scores, response_sha, error) in zip(tasks, executor.map(predict_group, tasks)):
            request_id = f"{hla}:{task[0][1]}"
            if error:
                unavailable[request_id] = {"error": error, "peptides": len(task[1])}
            else:
                receipts[request_id] = response_sha
            features.update({(peptide, hla): v for peptide, v in scores.items()})
    ranks = {unit_ref(key): features[key[1:]] for key in values if key[1:] in features}
    compare.atomic_json(WORK / "el_ranks.json", {
        "method": "netmhcpan_el-4.1", "source": SITE, "response_hashes": receipts, "ranks": ranks,
        "unavailable": unavailable, "eligible_before_rank_fetch": len(values),
    })
    print(f"Retrieved and verified EL ranks for {len(ranks)} units.")


def freeze():
    values, subjects = lookup_input()
    ranks = compare.load(WORK / "el_ranks.json")["ranks"]
    if not ranks.keys() <= {unit_ref(k) for k in values}:
        raise ValueError("Rank cache and source keys differ")
    by_patient = {p: [] for p in sorted(subjects)}
    unit_mapping = {}
    for key, expression in sorted(values.items()):
        ref = unit_ref(key)
        unit_mapping[ref] = key
        by_patient[key[0]].append({"unit_ref": ref, "el_percentile": ranks.get(ref), "expression": expression})
    candidates = {"study_id": STUDY, "patients": [
        {"subject_ref": p, "units": units} for p, units in by_patient.items()
    ]}
    entries, exclusions = compare.nominations(PLAN, candidates, compare.models())
    compare.atomic_json(WORK / "frozen_key.json", {
        "scope": PLAN["mode"], "entries": entries, "eligibility_audit": exclusions,
        "unit_mapping": unit_mapping,
    })
    compare.atomic_json(OUT / "blinded_list.json", {
        "study_id": STUDY, "mode": PLAN["mode"],
        "units": [{k: row[k] for k in ("blind_id", "unit_ref")} for row in entries],
    })
    compare.atomic_json(WORK / "candidates.json", candidates)
    expected = {
        "runner": compare.digest(Path(__file__)),
        "evaluator": compare.digest(Path(__file__).with_name("evaluate_public_neostim.py")),
        "workflow": compare.digest(Path(compare.__file__)),
        "plan": compare.sha(compare.canonical(PLAN)),
        "ranks": compare.digest(WORK / "el_ranks.json"),
        "candidate_features": compare.digest(WORK / "candidates.json"),
        "key": compare.digest(WORK / "frozen_key.json"),
        "blinded_list": compare.digest(OUT / "blinded_list.json"),
    }
    compare.atomic_json(OUT / "freeze_receipt.json", {
        "mode": PLAN["mode"], "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "source": SOURCE_URL, "source_sha256": SOURCE_HASH, "weights_sha256": compare.WEIGHTS_HASH,
        "hashes": expected, "plan": PLAN, "feature_complete_patients": exclusions,
    })
    print(f"Frozen {len(entries)} nominated units across {len(subjects)} recorded patients.")


if __name__ == "__main__":
    {"ranks": fetch_ranks, "freeze": freeze}[sys.argv[1]]()
