"""Run a retrospective AlphaGenome 2 expression pilot on the NEO-STIM panel."""

import argparse
from collections import Counter, defaultdict
import importlib.metadata
import json
import math
import os
from pathlib import Path
import subprocess
import time
from urllib.parse import quote

from run_public_neostim import ROOT, SOURCE, STUDY, compare, lookup_input, sheet, unit_key, unit_ref
from correct_public_neostim_calls import collapse, status


WORK = ROOT / "work/alphagenome2_pilot"
OUT = ROOT / "outputs/alphagenome2_pilot_20261125"
PRIOR = ROOT / "work/public_neostim_20261124/full_replay"
ENSEMBL = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"


def get_reference(url, path):
    if not path.exists():
        response = subprocess.run(["curl", "-fsS", "--max-time", "25", "-H",
                                   "Accept: application/json", url], capture_output=True, check=True)
        save(path, json.loads(response.stdout))
        time.sleep(.2)
    return compare.load(path)


def resolve_previous_symbol(symbol):
    cache = WORK / "symbol_aliases"
    cache.mkdir(exist_ok=True)
    for field in ("prev_symbol", "alias_symbol"):
        url = f"https://rest.genenames.org/fetch/{field}/{quote(symbol)}"
        document = get_reference(url, cache / f"{symbol}_{field}.json")
        approved = [r for r in document["response"]["docs"] if r.get("status") == "Approved"
                    and symbol in r.get(field, []) and r.get("ensembl_gene_id")]
        if len(approved) > 1:
            raise ValueError(f"Ambiguous HGNC symbol: {symbol}")
        if approved:
            record = approved[0]
            url = "https://rest.ensembl.org/lookup/id/" + record["ensembl_gene_id"] + "?content-type=application/json"
            gene = get_reference(url, cache / f"{symbol}_ensembl.json")
            if gene.get("display_name") != record["symbol"]:
                raise ValueError(f"HGNC and Ensembl disagree: {symbol}")
            return gene, {"hgnc_id": record["hgnc_id"], "current_symbol": record["symbol"], "matched_field": field}
    return None, None


def save(path, value):
    """Allow deterministic preparation to resume, with incompatible revisions rejected."""
    if path.exists():
        if compare.load(path) != value:
            raise ValueError(f"Existing artifact differs; use a new pilot directory: {path.name}")
    else:
        compare.atomic_json(path, value)


def prepare():
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    values, _ = lookup_input()
    ranks = compare.load(PRIOR / "complete_ranks.json")
    annotations = defaultdict(set)
    for row in sheet("Research scale", 9):
        key = unit_key(row)
        if key in values:
            annotations[key].add(row[3])
    if any(len(annotations[key]) != 1 for key in values):
        raise ValueError("Missing or conflicting gene identity")
    records = [{"unit_ref": unit_ref(key), "patient": key[0], "peptide": key[1],
                "hla": key[2], "gene": next(iter(annotations[key])),
                "measured_rna_tpm": value, "el_percentile": ranks[unit_ref(key)]}
               for key, value in sorted(values.items())]
    save(WORK / "candidates.json", records)
    plan = {
        "study": "NEO-STIM Research scale, previously evaluated public human panel",
        "scope": "Retrospective exploratory gene-expression augmentation with leave-one-patient-out evaluation",
        "mutation_coordinates": "The source supplies genes and protein changes. This pilot predicts reference-gene activity.",
        "condition": "CL:0000148",
        "condition_description": "Melanocyte reference as a melanoma lineage proxy; require API catalog confirmation",
        "model_version": "ALL_FOLDS",
        "organism": "HOMO_SAPIENS",
        "assembly": "GRCh38",
        "window_bases": 1048576,
        "rna_gene_mask_width": 200001,
        "feature": "GeneMaskScorer RNA_SEQ, mean exonic activity, correct gene strand, encode polyA plus paired track",
        "feature_imputation_modes_allowed": ["observed", "imputed_supported"],
        "comparators": ["frozen v04 EL only", "frozen v04 EL plus measured RNA"],
        "new_arm": "Frozen v04 challenger logit plus one fitted standardized AlphaGenome gene-expression feature",
        "fit": "Leave one patient out; exclude I/L-equivalent held-out peptides from training; fit intercept and nonnegative feature coefficient with mean patient-weighted logistic loss plus 0.5*(intercept^2+coefficient^2)/0.1. Training-only feature centering/scaling. Fixed C=0.1.",
        "k": 10,
        "ties": "Existing g2t-blinded-v1 hash using the original study, patient and unit reference",
        "endpoint": "Existing corrected exact peptide-HLA CD8 tetramer call after in vitro stimulation",
        "missingness": "Require an AG2 feature for every candidate. Evaluate all arms on the same complete original panel.",
        "statistics": "Paired patient hit differences, bootstrap mean difference interval, unresolved-call bounds, patient expression correlations",
        "limitations": ["Seven previously inspected patients", "Reference lineage expression may poorly represent tumor state", "Pretrained-model data overlap is unresolved", "Gene-level reference activity differs from variant RNA TPM", "Patient cross-validation supplies exploratory evidence"],
    }
    save(OUT / "plan.json", plan)
    print(f"Prepared {len(records)} units, {len({r['patient'] for r in records})} patients, {len({r['gene'] for r in records})} genes.")


def map_genes():
    records = compare.load(WORK / "candidates.json")
    genes = sorted({r["gene"] for r in records})
    raw_file = WORK / "ensembl_genes.json"
    if not raw_file.exists():
        query = json.dumps({"symbols": genes}).encode()
        response = subprocess.run(
            ["curl", "-fsS", "--max-time", "40", "-H", "Content-Type: application/json",
             "-H", "Accept: application/json", "--data-binary", "@-", ENSEMBL],
            input=query, capture_output=True, check=True,
        )
        save(raw_file, json.loads(response.stdout))
    raw = compare.load(raw_file)
    mapping = {}
    failures = []
    for symbol in genes:
        gene = raw.get(symbol)
        alias = None
        if gene is None:
            gene, alias = resolve_previous_symbol(symbol)
        if (not gene or gene.get("assembly_name") != "GRCh38" or gene.get("object_type") != "Gene"
                or (alias is None and gene.get("display_name") != symbol) or gene.get("species") != "homo_sapiens"):
            failures.append(symbol)
            continue
        start, end = gene["start"] - 1, gene["end"]
        if not 0 <= start < end or end - start > 1048576:
            failures.append(symbol)
            continue
        mapping[symbol] = {"gene_id": gene["id"], "chromosome": "chr" + gene["seq_region_name"],
                           "start": start, "end": end, "strand": "+" if gene["strand"] == 1 else "-", "alias_resolution": alias}
    save(WORK / "gene_mapping_complete.json", {"source": ENSEMBL, "raw_sha256": compare.digest(raw_file),
                                       "assembly": "GRCh38", "genes": mapping, "unmapped": failures})
    print(f"Mapped {len(mapping)}/{len(genes)} genes to GRCh38. Unmapped: {failures}")


def api_client():
    from dotenv import dotenv_values
    from alphagenome.models.v2 import dna_client

    local = WORK / "api.env"
    settings = dotenv_values(local) if local.exists() else {}
    key = (os.environ.get("ALPHA_GENOME_API_KEY") or os.environ.get("ALPHAGENOME_API_KEY")
           or settings.get("ALPHA_GENOME_API_KEY") or settings.get("ALPHAGENOME_API_KEY"))
    if not key:
        raise ValueError("AlphaGenome access pending. Set ALPHA_GENOME_API_KEY or store it in work/alphagenome2_pilot/api.env.")
    return dna_client.create(key, model_version=dna_client.ModelVersion.ALL_FOLDS)


def freeze_inputs():
    mapping = compare.load(WORK / "gene_mapping_complete.json")
    if mapping["unmapped"]:
        raise ValueError("Resolve all gene mappings before any prediction")
    files = {"plan": OUT / "plan.json", "candidates": WORK / "candidates.json",
             "mapping": WORK / "gene_mapping_complete.json", "runner": Path(__file__),
             "source": SOURCE, "scoring": Path(compare.__file__),
             "source_helpers": Path(__file__).with_name("run_public_neostim.py"),
             "outcome_helpers": Path(__file__).with_name("evaluate_public_neostim.py"),
             "decoder": Path(__file__).with_name("correct_public_neostim_calls.py"),
             "weights": ROOT / "handoff/blinded_comparison/weights.json"}
    save(OUT / "freeze.json", {
        "sdk_version": importlib.metadata.version("alphagenome"),
        "files": {name: {"path": str(path), "sha256": compare.digest(path)} for name, path in files.items()},
        "prior_outcomes_previously_inspected": True,
    })


def verify_inputs():
    freeze = compare.load(OUT / "freeze.json")
    for name, entry in freeze["files"].items():
        if compare.digest(Path(entry["path"])) != entry["sha256"]:
            raise ValueError(f"Frozen artifact changed: {name}")
    if freeze["sdk_version"] != importlib.metadata.version("alphagenome"):
        raise ValueError("SDK version differs from the frozen plan")
    return freeze


def cached_prediction(path, symbol, gene_id):
    data = compare.load(path)
    plan = compare.load(OUT / "plan.json")
    if (data.get("gene") != symbol or data.get("gene_id") != gene_id
            or data.get("condition") != plan["condition"]
            or data.get("freeze_sha256") != compare.digest(OUT / "freeze.json")):
        raise ValueError(f"Cached prediction provenance differs: {path.name}")
    compare.number(data["value"], -math.inf, math.inf, "AG2 feature")
    return data


def predict():
    import numpy as np
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, interval_scorers

    verify_inputs()
    plan = compare.load(OUT / "plan.json")
    model = api_client()
    catalog = model.supported_conditions(dna_client.Organism.HOMO_SAPIENS)
    condition = catalog[catalog["condition"] == plan["condition"]]
    if len(condition) != 1 or "melanocyte" not in str(condition.iloc[0]["biosample_name"]).lower():
        raise ValueError("Frozen melanocyte condition is absent or mismatched in the API catalog")
    save(WORK / "condition.json", json.loads(condition.to_json(orient="records")))
    mapping = compare.load(WORK / "gene_mapping_complete.json")["genes"]
    cache = WORK / "predictions"
    cache.mkdir(exist_ok=True)
    for symbol, gene in sorted(mapping.items()):
        path = cache / f"{gene['gene_id']}.json"
        if path.exists():
            cached_prediction(path, symbol, gene["gene_id"])
            continue
        tss = gene["start"] if gene["strand"] == "+" else gene["end"] - 1
        interval = genome.Interval(gene["chromosome"], tss, tss + 1).resize(1048576)
        scores = model.score_interval(
            interval=interval, condition=plan["condition"],
            interval_scorers=[interval_scorers.RECOMMENDED_INTERVAL_SCORERS["RNA_SEQ"]],
        )[0]
        ids = scores.obs["gene_id"].astype(str).str.split(".").str[0]
        rows = scores[ids == gene["gene_id"]]
        if rows.n_obs != 1:
            raise ValueError(f"Predicted gene identity ambiguous: {symbol}")
        tracks = rows.var
        keep = ((tracks["strand"] == gene["strand"]) & (tracks["data_pipeline"] == "encode")
                & (tracks["Assay title"] == "polyA plus RNA-seq") & (tracks["endedness"] == "paired")
                & tracks["imputation_mode"].isin(plan["feature_imputation_modes_allowed"]))
        selected = rows[:, keep]
        if selected.n_vars != 1:
            raise ValueError(f"Expected one frozen RNA track for {symbol}, received {selected.n_vars}")
        value = float(np.asarray(selected.X).item())
        if not math.isfinite(value):
            raise ValueError(f"Nonfinite expression prediction: {symbol}")
        save(path, {"gene": symbol, "gene_id": gene["gene_id"], "value": value,
                    "condition": plan["condition"], "freeze_sha256": compare.digest(OUT / "freeze.json"),
                    "track": json.loads(selected.var.to_json(orient="records"))})
        print(f"Predicted {symbol}", flush=True)
        time.sleep(0.5)
    print("All gene predictions cached. Run evaluate to compare the three arms.")


def baseline_records():
    records = compare.load(WORK / "candidates.json")
    weights = compare.models()
    for row in records:
        row["scores"] = compare.rank_scores(weights, row["el_percentile"], row["measured_rna_tpm"])
    return records


def assay_calls(records):
    wells = defaultdict(Counter)
    wanted = {row["unit_ref"] for row in records}
    for row in sheet("Research scale"):
        ref = unit_ref(unit_key(row))
        if ref in wanted and row[9] is not None:
            wells[ref][status(row)] += 1
    return {ref: collapse(wells[ref]) for ref in wanted}


def top_ten(records, arm):
    def order(row):
        tie = compare.sha(compare.canonical(["g2t-blinded-v1", STUDY, row["patient"], row["unit_ref"]]))
        return -row["scores"][arm], tie, row["unit_ref"]

    return sorted(records, key=order)[:10]


def baseline():
    records = baseline_records()
    calls = assay_calls(records)
    result = {arm: Counter(calls[row["unit_ref"]] for patient in sorted({r["patient"] for r in records})
                          for row in top_ten([r for r in records if r["patient"] == patient], arm))
              for arm in compare.ARMS}
    previous = compare.load(ROOT / "outputs/public_neostim_20261124/full_replay/evaluation.json")
    if {arm: dict(counts) for arm, counts in result.items()} != previous["arm_status_counts"]:
        raise ValueError("Existing comparator replay differs")
    prior_key = compare.load(PRIOR / "nomination_key.json")
    for arm in compare.ARMS:
        current = {row["unit_ref"] for patient in {r["patient"] for r in records}
                   for row in top_ten([r for r in records if r["patient"] == patient], arm)}
        original = {r["unit_ref"] for r in prior_key["entries"] if arm in r["rank"]}
        if current != original:
            raise ValueError("Comparator nominations differ from the prior frozen comparison")
    save(OUT / "baseline_replay.json", {"comparison": "Existing models replay only", "patients": previous["patients"],
         "candidate_pairs": len(records), "arm_status_counts": result,
         "alphagenome_predictions_run": False, "previous_result_sha256": compare.digest(
             ROOT / "outputs/public_neostim_20261124/full_replay/evaluation.json")})
    print({arm: dict(counts) for arm, counts in result.items()})


def evaluate():
    import numpy as np
    from scipy.optimize import minimize
    from scipy.special import expit, logit
    from scipy.stats import spearmanr

    verify_inputs()
    records = baseline_records()
    mapping = compare.load(WORK / "gene_mapping_complete.json")["genes"]
    manifest = {}
    for symbol, gene in mapping.items():
        path = WORK / "predictions" / f"{gene['gene_id']}.json"
        data = cached_prediction(path, symbol, gene["gene_id"])
        manifest[symbol] = {"value": compare.number(data["value"], -math.inf, math.inf, "AG2 feature"),
                            "sha256": compare.digest(path)}
    save(OUT / "prediction_manifest.json", manifest)
    calls = assay_calls(records)
    patients = sorted({row["patient"] for row in records})
    folds, nominees = [], []
    for patient in patients:
        test = [row for row in records if row["patient"] == patient]
        heldout_peptides = {r["peptide"].replace("I", "L") for r in test}
        train = [r for r in records if r["patient"] != patient and calls[r["unit_ref"]] in compare.INTERPRETABLE
                 and r["peptide"].replace("I", "L") not in heldout_peptides]
        if not train:
            raise ValueError("No eligible training records")
        raw = np.array([manifest[r["gene"]]["value"] for r in train])
        mean, scale = float(raw.mean()), float(raw.std())
        scale = scale or 1.0
        x = (raw - mean) / scale
        offset = logit([r["scores"]["challenger"] for r in train])
        labels = np.array([calls[r["unit_ref"]] == "positive" for r in train], dtype=float)
        train_sizes = Counter(r["patient"] for r in train)
        weights = np.array([1 / train_sizes[r["patient"]] for r in train])
        weights /= weights.sum()

        def loss(beta):
            eta = offset + beta[0] + beta[1] * x
            return float(np.dot(weights, np.logaddexp(0, eta) - labels * eta) + np.dot(beta, beta) / .2)

        fit = minimize(loss, np.zeros(2), bounds=[(None, None), (0, None)], method="L-BFGS-B")
        if not fit.success:
            raise ValueError(f"Augmentation fit failed: {fit.message}")
        for row in test:
            feature = (manifest[row["gene"]]["value"] - mean) / scale
            row["scores"]["alphagenome_augmented"] = float(expit(logit(row["scores"]["challenger"]) + fit.x[0] + fit.x[1] * feature))
        counts = {}
        selections = {}
        for arm in (*compare.ARMS, "alphagenome_augmented"):
            selected = top_ten(test, arm)
            if len(selected) != 10:
                raise ValueError("Patient has fewer than ten candidates")
            counts[arm] = dict(Counter(calls[r["unit_ref"]] for r in selected))
            selections[arm] = {r["unit_ref"] for r in selected}
            nominees.extend({"patient": patient, "arm": arm, "unit_ref": r["unit_ref"]} for r in selected)
        bounds = {}
        for comparator in compare.ARMS:
            new_only = selections["alphagenome_augmented"] - selections[comparator]
            old_only = selections[comparator] - selections["alphagenome_augmented"]
            confirmed = sum(calls[r] == "positive" for r in new_only) - sum(calls[r] == "positive" for r in old_only)
            bounds[comparator] = [confirmed - sum(calls[r] not in compare.INTERPRETABLE for r in old_only),
                                  confirmed + sum(calls[r] not in compare.INTERPRETABLE for r in new_only)]
        rho = spearmanr([r["measured_rna_tpm"] for r in test], [manifest[r["gene"]]["value"] for r in test])
        folds.append({"patient": patient, "training_rows": len(train), "fit": fit.x.tolist(),
                      "expression_spearman": float(rho.statistic) if math.isfinite(rho.statistic) else None,
                      "arm_status_counts": counts, "gain_bounds": bounds})
    deltas = {}
    for comparator in compare.ARMS:
        differences = [f["arm_status_counts"]["alphagenome_augmented"].get("positive", 0)
                       - f["arm_status_counts"][comparator].get("positive", 0) for f in folds]
        rng = np.random.default_rng(20261125)
        samples = rng.choice(differences, size=(10000, len(patients)), replace=True).mean(axis=1)
        deltas[comparator] = {"extra_confirmed_hits": sum(differences), "mean_gain_per_patient": float(np.mean(differences)),
                              "descriptive_bootstrap_95": np.quantile(samples, [.025, .975]).tolist(),
                              "total_gain_bounds_with_unresolved_calls": [sum(f["gain_bounds"][comparator][i] for f in folds) for i in range(2)],
                              "patient_gains": differences}
    save(OUT / "evaluation.json", {"scope": "Retrospective leave-one-patient-out exploratory pilot",
         "freeze_sha256": compare.digest(OUT / "freeze.json"), "prediction_manifest_sha256": compare.digest(OUT / "prediction_manifest.json"),
         "patients": len(patients), "per_patient": folds, "comparisons": deltas, "nominations": nominees})
    print(deltas)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("prepare", "map", "freeze", "predict", "baseline", "evaluate"))
    args = parser.parse_args()
    try:
        {"prepare": prepare, "map": map_genes, "freeze": freeze_inputs,
         "predict": predict, "baseline": baseline, "evaluate": evaluate}[args.step]()
    except (ValueError, FileNotFoundError) as exc:
        raise SystemExit(str(exc)) from None


if __name__ == "__main__":
    main()
