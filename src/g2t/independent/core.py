"""Species-aware assay evaluation and label-independent peptide features."""
from __future__ import annotations

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re

AA = "ACDEFGHIKLMNPQRSTVWY"
ENDPOINTS = {"human": {"t_cell_recognition"},
             "canine": {"dla_binding", "stable_dla_complex", "t_cell_recognition"}}


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def file_hash(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def code_hash():
    # Also protect the reused overlap index; do not change old model packages.
    from ..research import overlap
    paths = sorted(Path(__file__).parent.glob("*.py")) + [Path(overlap.__file__)]
    return digest({p.name: file_hash(p) for p in paths})


def write_new(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def canonical_hla(value):
    value = value.strip().replace("*", "")
    if not re.fullmatch(r"HLA-[ABC][0-9]{2,3}:[0-9]{2,3}", value):
        raise ValueError("expected a high-resolution human HLA allele")
    return value[:5] + "*" + value[5:]


def validate_identity(row):
    if row.get("species") not in ENDPOINTS or row.get("endpoint") not in ENDPOINTS[row["species"]]:
        raise ValueError("unsupported species/endpoint")
    p = row["peptide"]
    if not isinstance(p, str) or not 8 <= len(p) <= 12 or set(p) - set(AA):
        raise ValueError("expected a canonical 8–12 residue peptide")
    molecule = row["molecule"]
    if row["species"] == "human":
        if canonical_hla(molecule) != molecule:
            raise ValueError("human allele must be canonical")
    elif not re.fullmatch(r"DLA-[0-9]+\*[0-9]{3}:[0-9]{2}", molecule):
        raise ValueError("canine prediction requires an explicit DLA allele")
    if not isinstance(row.get("record_id"), str) or not row["record_id"]:
        raise ValueError("record ID required")


def sequence_features(row, alleles):
    """No labels, expression imputation, remote models, or genomic inference."""
    validate_identity(row)
    if row["species"] != "human" or row["endpoint"] != "t_cell_recognition":
        raise ValueError("human peptide baseline cannot score this species/endpoint")
    peptide = row["peptide"]
    counts = Counter(peptide)
    return ([len(peptide)] + [counts[a] / len(peptide) for a in AA]
            + [float(row["molecule"].startswith("HLA-" + locus)) for locus in "ABC"]
            + [float(row["molecule"] == a) for a in alleles])


def validate_join(predictions, outcomes):
    """Require identical assay units, not merely similarly ordered rows."""
    def keyed(rows):
        result = {}
        for row in rows:
            validate_identity(row)
            if row["record_id"] in result:
                raise ValueError("duplicate assay record ID")
            result[row["record_id"]] = row
        return result
    p, o = keyed(predictions), keyed(outcomes)
    if p.keys() != o.keys():
        raise ValueError("outcome and prediction IDs differ")
    joined = []
    for key, pred in p.items():
        observed = o[key]
        for field in ("species", "endpoint", "molecule", "peptide"):
            if pred[field] != observed[field]:
                raise ValueError("assay identity mismatch: " + field)
        score = pred["score"]
        if isinstance(score, bool) or not isinstance(score, (int, float)) or not math.isfinite(score) or not 0 <= score <= 1:
            raise ValueError("finite probability-like score in [0,1] required")
        if observed["label"] is not None and type(observed["label"]) is not bool:
            raise ValueError("experimental label must be boolean or unknown")
        joined.append({**pred, "label": observed["label"]})
    return joined


def binding_label(stability, endpoint):
    if stability not in {"++", "+-", "--"}:
        raise ValueError("unknown experimental stability category")
    if endpoint == "dla_binding":
        return stability in {"++", "+-"}
    if endpoint == "stable_dla_complex":
        return stability == "++"
    raise ValueError("binding assay is not a T-cell recognition outcome")


def metrics(rows):
    import numpy as np
    from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
    scored = [r for r in rows if r["label"] is not None]
    if not scored:
        raise ValueError("no experimental outcomes")
    y = np.asarray([r["label"] for r in scored], dtype=int)
    p = np.asarray([r["score"] for r in scored])
    both = len(set(y)) == 2
    bins = []
    for i in range(10):
        mask = (p >= i / 10) & ((p < (i+1) / 10) if i < 9 else (p <= 1))
        if mask.any():
            bins.append({"lower": i/10, "upper": (i+1)/10, "n": int(mask.sum()),
                         "mean_score": float(p[mask].mean()), "observed_rate": float(y[mask].mean())})
    return {"rows": len(scored), "unknown_rows": len(rows) - len(scored),
            "positives": int(y.sum()), "prevalence": float(y.mean()),
            "auroc": float(roc_auc_score(y, p)) if both else None,
            "average_precision": float(average_precision_score(y, p)) if both else None,
            "brier": float(brier_score_loss(y, p)), "mean_score": float(p.mean()),
            "test_prevalence_constant_brier_descriptive_only": float(y.mean()*(1-y.mean())),
            "reliability_bins": bins}


def sequence_clusters(rows):
    """Connected components of exact/one-edit/I-L matches, ignoring outcomes."""
    from ..research.overlap import SequenceIndex
    parent = list(range(len(rows)))
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    index = SequenceIndex(rows)
    for i, row in enumerate(rows):
        for indices in index.matches(row["peptide"]).values():
            for j in indices:
                a, b = root(i), root(j)
                parent[max(a, b)] = min(a, b)
    return [root(i) for i in range(len(rows))]


def paired_bootstrap(rows, baseline, *, replicates=300, seed=619):
    import numpy as np
    if not 20 <= replicates <= 2000 or len(rows) != len(baseline):
        raise ValueError("invalid bootstrap inputs")
    clusters = sequence_clusters(rows)
    groups = {}
    for i, c in enumerate(clusters):
        groups.setdefault(c, []).append(i)
    buckets = list(groups.values())
    rng = np.random.default_rng(seed)
    values = {k: [] for k in ("auroc", "average_precision", "brier")}
    for _ in range(replicates):
        indices = [i for j in rng.integers(0, len(buckets), len(buckets)) for i in buckets[j]]
        a = metrics([rows[i] for i in indices])
        b = metrics([{**rows[i], "score": baseline[i]} for i in indices])
        for k in values:
            if a[k] is not None and b[k] is not None:
                values[k].append(a[k] - b[k])
    return {"unit": "peptide sequence family; not patient", "families": len(groups),
            "replicates": replicates, "seed": seed,
            "limitation": "Patient/study IDs unavailable. Inter-family patient dependence is unmeasured; intervals are conditional and may be too narrow.",
            "model_minus_baseline_percentile_95": {
                k: {"interval": np.quantile(v, [.025, .975]).tolist() if v else None,
                    "usable_replicates": len(v)} for k, v in values.items()}}
