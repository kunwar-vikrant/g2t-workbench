"""Frozen, separately named human peptide baseline on authors' CEDAR export.

Archive includes outcomes and is public: this is a local prediction freeze,
not a prospective blinded trial or proof of patient/study independence.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import platform
import zipfile

from .core import (AA, canonical_hla, code_hash, digest, file_hash, metrics,
                   paired_bootstrap, sequence_features, validate_identity,
                   validate_join, write_new)

ARCHIVE_SHA256 = "adf02eb5054a8aa4b6eccd3b6e0ff1200889d41ae05655fd6e55c5c347f720d9"
TRAIN = "data/01_data/01_Validated_neoepitopes.txt"
TEST = "data/01_data/01_cedar_benchmark_neoepitopes.tsv"
TEST_FEATURES = "data/02_feature_data/02_Benchmark_neoepitopes_calculated_features.tsv"
SOURCE = "https://raw.githubusercontent.com/SRHgroup/IMPROVE_paper/main/data.zip"
PAPER = "https://doi.org/10.3389/fimmu.2024.1360281"
MODEL_ID = "human-peptide-composition-lr-01"
PLAN = {
    "model_id": MODEL_ID, "species": "human", "endpoint": "t_cell_recognition",
    "unit": "curated peptide/HLA assay record; patient IDs unavailable externally",
    "features": ["length", "20 amino-acid fractions", "HLA locus A/B/C", "training-only HLA one-hot"],
    "algorithm": "StandardScaler then unweighted L2 LogisticRegression; C=0.1; lbfgs; max_iter=2000; seed=619",
    "selection": "canonical 8–12 residue mutant peptides, high-resolution HLA A/B/C; no outcome selection externally",
    "primary_cohort": "archive CEDAR records with provided NetMHCpan4.1 RankEL < 2; same broad filter as paper, not a reproduction of its exact cohort",
    "secondary_cohort": "all valid CEDAR archive records, including RankEL >= 2",
    "deduplication": "training same patient/peptide/HLA duplicates collapsed; conflicting training labels excluded as a group; external rows preserved and sequence-family dependence reported",
    "overlap": "remove TRAINING mutant peptides matching external mutant peptides exactly, one substitution, one indel or I/L-equivalence; no outcome-driven external purging",
    "tuning": "none; one predeclared model, no CEDAR-driven optimization or calibration",
    "comparators": ["frozen training prevalence", "provided negative RankEL as a ranking score only"],
    "uncertainty": "300 paired sequence-family bootstrap resamples, seed 619; not patient confidence intervals",
    "promotion": "never auto-promote; exploratory retrospective benchmark only",
    "old_window_model": "unchanged; this experiment does not validate the NCI window model",
}


def stamp():
    return datetime.now(timezone.utc).isoformat()


def archive_members(path):
    if file_hash(path) != ARCHIVE_SHA256:
        raise ValueError("archive checksum differs from reviewed source")
    with zipfile.ZipFile(path) as archive:
        data = {}
        for name in (TRAIN, TEST, TEST_FEATURES):
            info = archive.getinfo(name)
            if info.file_size > 15000000:
                raise ValueError("oversized source member")
            data[name] = archive.read(name)
    return data


def table(data, *, indexed=False):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")
    header = next(reader)
    if len(set(header)) != len(header):
        raise ValueError("duplicate source columns")
    rows = []
    for line, values in enumerate(reader, 2):
        if indexed:
            if len(values) != len(header) + 1 or not values[0].isdigit():
                raise ValueError("expected explicit unlabelled integer source-index column")
            values = values[1:]
        if len(values) != len(header):
            raise ValueError("source row width mismatch")
        rows.append((line, dict(zip(header, values))))
    return rows


def identity(line, row, prefix):
    result = {"record_id": f"{prefix}-{line:06d}", "source_row": line,
              "species": "human", "endpoint": "t_cell_recognition",
              "peptide": row["Mut_peptide"].strip(),
              "molecule": canonical_hla(row["HLA_allele"])}
    validate_identity(result)
    return result


def label(value):
    if value not in {"yes", "no", "0", "1"}:
        raise ValueError("unrecognized experimental outcome; unknown is not negative")
    return value in {"yes", "1"}


def features_only(members):
    raw, feature = table(members[TEST], indexed=True), table(members[TEST_FEATURES])
    if len(raw) != len(feature):
        raise ValueError("CEDAR source/feature row counts differ")
    rows = []
    for (line, r), (_, f) in zip(raw, feature):
        # Ignore response in both tables until the separately invoked evaluate phase.
        if any(r[k] != f[k] for k in ("Mut_peptide", "Norm_peptide", "HLA_allele")):
            raise ValueError("CEDAR feature/source identity mismatch")
        row = identity(line, r, "cedar")
        rank = float(f["RankEL_4.1"])
        import math
        if not math.isfinite(rank) or not 0 <= rank <= 100:
            raise ValueError("invalid percentile rank")
        rows.append({**row, "rank_el": rank, "primary": rank < 2})
    return rows


def training_rows(members):
    groups = defaultdict(list)
    for line, raw in table(members[TRAIN]):
        if raw["validation"] != "Sufficient" or not raw["Patient"].strip():
            raise ValueError("training assay status/patient missing")
        row = {**identity(line, raw, "improve"), "patient": raw["Patient"],
               "label": label(raw["response"]), "cohort": raw["cohort"]}
        groups[(row["patient"], row["peptide"], row["molecule"])].append(row)
    kept, exclusions, duplicates = [], [], []
    for group in groups.values():
        if len({r["label"] for r in group}) != 1:
            exclusions.extend(r["record_id"] for r in group)
        else:
            kept.append(group[0])
            duplicates.extend(r["record_id"] for r in group[1:])
    return kept, {"duplicate_rows_collapsed": duplicates, "conflicting_assay_rows_excluded": exclusions}


def purge(rows, reference):
    from ..research.overlap import SequenceIndex
    index = SequenceIndex(reference)
    kept, excluded = [], []
    for row in rows:
        reasons = [k for k, ids in index.matches(row["peptide"]).items() if ids]
        if reasons:
            excluded.append({"record_id": row["record_id"], "reasons": reasons})
        else:
            kept.append(row)
    return kept, {"input_rows": len(rows), "retained_rows": len(kept),
                  "excluded_rows": len(excluded), "exclusions": excluded,
                  "reason_counts": dict(Counter(k for r in excluded for k in r["reasons"]))}


def fit(rows):
    import numpy as np
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.exceptions import ConvergenceWarning
    import warnings
    alleles = sorted({r["molecule"] for r in rows})
    x = np.asarray([sequence_features(r, alleles) for r in rows])
    y = np.asarray([r["label"] for r in rows])
    scaler = StandardScaler().fit(x)
    model = LogisticRegression(C=.1, solver="lbfgs", max_iter=2000, random_state=619)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        model.fit(scaler.transform(x), y)
    return {"species": "human", "endpoint": "t_cell_recognition", "model_id": MODEL_ID,
            "alleles": alleles, "feature_names": ["length"] + ["fraction_"+a for a in AA]
            + ["locus_"+a for a in "ABC"] + alleles,
            "mean": scaler.mean_.tolist(), "scale": scaler.scale_.tolist(),
            "coef": model.coef_[0].tolist(), "intercept": float(model.intercept_[0]),
            "training_prevalence": float(y.mean()), "training_rows": len(rows),
            "training_positives": int(y.sum()), "training_patients": sorted({r["patient"] for r in rows}),
            "training_record_ids": [r["record_id"] for r in rows]}


def predict(model, rows):
    import numpy as np
    from scipy.special import expit
    if (model["species"], model["endpoint"]) != ("human", "t_cell_recognition"):
        raise ValueError("unsupported model contract")
    x = np.asarray([sequence_features(r, model["alleles"]) for r in rows])
    return expit(((x-model["mean"])/model["scale"]) @ np.asarray(model["coef"]) + model["intercept"]).tolist()


def freeze(archive, output):
    import numpy
    import scipy
    import sklearn
    output = Path(output)
    # A second run gets its own folder. No replacement of an earlier freeze.
    if output.exists() and any(output.iterdir()):
        raise ValueError("freeze directory must be empty")
    output.mkdir(parents=True, exist_ok=True)
    members = archive_members(archive)
    target = features_only(members)
    train, dedup = training_rows(members)
    train, overlap = purge(train, target)
    if len({r["label"] for r in train}) != 2:
        raise ValueError("need both training classes")
    write_new(output / "plan.json", {**PLAN, "created_utc": stamp(), "code_hash": code_hash(),
              "archive_sha256": ARCHIVE_SHA256, "source_url": SOURCE, "publication": PAPER,
              "member_sha256": {k: __import__('hashlib').sha256(v).hexdigest() for k, v in members.items()},
              "runtime": {"python": platform.python_version(), "numpy": numpy.__version__,
                          "scipy": scipy.__version__, "sklearn": sklearn.__version__},
              "access_statement": "Public archive contains outcomes; author paper aggregate outcomes already known. Local pipeline does not use CEDAR outcomes until evaluate; no prospective blinding claim."})
    model = fit(train)
    scores = predict(model, target)
    write_new(output / "training_audit.json", {"deduplication": dedup, "external_sequence_purge": overlap,
              "patient_independence": "unresolved: external source omits patient/publication IDs",
              "pretrained_model_training_overlap": "none used; provided RankEL only selects a source-defined cohort and supplies a separate comparator",
              "external_duplicate_peptide_hla_rows": len(target)-len({(r['peptide'],r['molecule']) for r in target})})
    write_new(output / "model.json", model)
    predictions = [{**r, "score": p} for r, p in zip(target, scores)]
    write_new(output / "predictions.json", {"created_utc": stamp(), "model_id": MODEL_ID,
              "model_digest": digest(model), "rows": predictions})
    files = ["plan.json", "training_audit.json", "model.json", "predictions.json"]
    write_new(output / "freeze.json", {"created_utc": stamp(), "code_hash": code_hash(),
              "archive_sha256": ARCHIVE_SHA256, "files": {n: file_hash(output/n) for n in files},
              "outcomes_evaluated": False})
    return {"train_rows": len(train), "train_positives": model["training_positives"],
            "external_rows": len(target), "primary_rows": sum(r["primary"] for r in target),
            "training_rows_purged": overlap["excluded_rows"]}


def evaluate(archive, output):
    output = Path(output)
    frozen = json.loads((output/"freeze.json").read_text())
    if frozen["code_hash"] != code_hash() or file_hash(archive) != frozen["archive_sha256"]:
        raise ValueError("code/source changed after freeze")
    for name, expected in frozen["files"].items():
        if file_hash(output/name) != expected:
            raise ValueError("frozen artifact changed: " + name)
    model = json.loads((output/"model.json").read_text())
    saved = json.loads((output/"predictions.json").read_text())
    predictions = saved["rows"]
    if digest(model) != saved["model_digest"]:
        raise ValueError("frozen model digest mismatch")
    replay = predict(model, predictions)
    if max(abs(a-b["score"]) for a,b in zip(replay,predictions)) > 1e-12:
        raise ValueError("frozen predictions do not reproduce")
    # Receipt is exclusive and precedes outcome decoding: failures burn this run.
    write_new(output/"outcome_access.json", {"created_utc": stamp(), "freeze_sha256": file_hash(output/"freeze.json"),
              "statement": "retrospective outcome access; never reuse this run as an untouched external test"})
    members = archive_members(archive)
    outcomes = [{**identity(i,r,"cedar"), "label": label(r["response"])} for i,r in table(members[TEST], indexed=True)]
    rows = validate_join(predictions, outcomes)
    reports = {}
    for name, cohort in (("primary_rank_el_lt_2", [r for r in rows if r["primary"]]), ("all_archive_rows", rows)):
        constant = [model["training_prevalence"]] * len(cohort)
        baseline = metrics([{**r,"score":p} for r,p in zip(cohort,constant)])
        # Rank scores aren't calibrated probabilities; never compute their Brier.
        from sklearn.metrics import roc_auc_score, average_precision_score
        y = [r["label"] for r in cohort]
        ranks = [-r["rank_el"] for r in cohort]
        reports[name] = {"model": metrics(cohort), "training_prevalence_baseline": baseline,
            "provided_rank_el_ranking_comparator": {"auroc": float(roc_auc_score(y,ranks)),
                "average_precision": float(average_precision_score(y,ranks)),
                "training_overlap": "not audited; provided published predictions, not an independent learned comparator"},
            "uncertainty_vs_constant": paired_bootstrap(cohort,constant),
            "unseen_hla_rows": sum(r["molecule"] not in model["alleles"] for r in cohort)}
    observed = Counter(r["peptide"] for r in rows)
    report = {"created_utc": stamp(), "model_id": MODEL_ID, "reports": reports,
        "status": "retrospective external-source peptide benchmark; patient/study independence unresolved",
        "external_rows": len(rows), "external_unique_peptides": len(observed),
        "freeze_sha256": file_hash(output/"freeze.json"),
        "model_digest": digest(model), "replay_max_absolute_error": max(abs(a-b["score"]) for a,b in zip(replay,predictions)),
        "paper_cohort": {"reported_rows": 2436, "reported_positives": 548,
            "archive_rows": len(rows), "our_rank_filtered_rows": sum(r["primary"] for r in rows),
            "interpretation": "Different archive/cohort counts; not a reproduction of the published performance. All valid archive rows retained; overlap removed from training instead."},
        "limitations": ["No external patient/publication IDs: patient/study independence and patient bootstrap unavailable.",
            "No patient top-k ranking: patient IDs must not be invented from rows.",
            "Source T-cell assays differ from development multimer screening; negatives are assay-contextual, not proof of non-immunogenicity.",
            "Archive has repeated peptide/HLA units. Retained source records are correlated; sequence-family bootstrap is conditional.",
            "Training cohort preselection and external prevalence differ; probabilities are not clinically calibrated.",
            "Not a validation of original mutation-window score, raw sequencing, variant calls, vaccines, drug response, safety, survival or clinical utility.",
            "One frozen baseline only; tuning after these outcomes requires a new untouched cohort."],
        "clinical_validation": False, "canine_validation": False, "automatic_model_promotion": False}
    write_new(output/"joined_outcomes.json", {"rows": rows})
    write_new(output/"evaluation.json", report)
    return {k: v["model"] for k,v in reports.items()}
