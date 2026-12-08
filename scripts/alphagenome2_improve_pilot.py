"""Mutation-specific AlphaGenome 2 pilot for the prepared IMPROVE bladder cohort."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import importlib.metadata
import io
import json
import math
from pathlib import Path
import subprocess
import threading
import time
from zipfile import ZipFile

from alphagenome2_pilot import api_client, save
from prepare_alphagenome2_improve import ROOT, SOURCE, SOURCE_SHA256, exact_key, compare


WORK = ROOT / "work/alphagenome2_improve"
OUT = ROOT / "outputs/alphagenome2_improve_20261125"
CONDITION = "UBERON:0018707_CL:1001428"
STUDY = "IMPROVE-bladder-AG2-mutation-pilot"
SEQUENCE_URL = "https://rest.ensembl.org/sequence/region/homo_sapiens"
SOURCE_CALLS = "data/01_data/01_Validated_neoepitopes.txt"
ARMS = ("binding_only", "challenger", "mutation_ag2", "mutation_ag2_C1", "mutation_ag2_C10")


def variant_key(row):
    return row["chromosome"], row["position"], row["ref"], row["alt"]


def variant_ref(key):
    return "v_" + compare.sha(compare.canonical(key))[:32]


def candidates():
    if compare.digest(SOURCE) != SOURCE_SHA256:
        raise ValueError("IMPROVE archive revision differs")
    return compare.load(WORK / "candidates.json")


def reference():
    """Check each plus-strand REF base against the explicitly requested GRCh38 assembly."""
    rows = candidates()
    loci = sorted({(r["chromosome"], r["position"]) for r in rows})
    cache = WORK / "reference_batches"
    cache.mkdir(exist_ok=True)
    bases, receipts = {}, {}
    for offset in range(0, len(loci), 50):
        batch = loci[offset:offset + 50]
        regions = [f"{chrom.removeprefix('chr')}:{pos}..{pos}:1" for chrom, pos in batch]
        path = cache / f"batch_{offset}.json"
        if not path.exists():
            response = subprocess.run(
                ["curl", "-fsS", "--max-time", "40", "-H", "Content-Type: application/json",
                 "-H", "Accept: application/json", "--data-binary", "@-", SEQUENCE_URL],
                input=json.dumps({"regions": regions}).encode(), capture_output=True, check=True)
            save(path, json.loads(response.stdout))
            time.sleep(.3)
        response = compare.load(path)
        indexed = {r["query"]: r for r in response}
        if len(indexed) != len(regions) or set(indexed) != set(regions):
            raise ValueError("Reference sequence response keys differ")
        for (chrom, pos), query in zip(batch, regions):
            row = indexed[query]
            if row["seq"] not in {"A", "C", "G", "T"} or "GRCh38" not in row["id"]:
                raise ValueError("Unexpected reference sequence or assembly")
            bases[chrom, pos] = row["seq"]
        receipts[path.name] = compare.digest(path)
        print(f"Reference bases verified {offset + len(batch)}/{len(loci)}", flush=True)
    mismatches = sorted({variant_key(r) for r in rows if bases[r["chromosome"], r["position"]] != r["ref"]})
    save(WORK / "reference_audit.json", {"endpoint": SEQUENCE_URL, "assembly": "GRCh38",
         "loci": len(loci), "mismatching_variants": mismatches, "batch_hashes": receipts})
    print(f"Reference mismatches: {len(mismatches)}")


def freeze():
    OUT.mkdir(exist_ok=True)
    audit = compare.load(WORK / "reference_audit.json")
    plan = {
        "study": STUDY, "scope": "Retrospective patient-held-out exploratory pilot on a previously used cohort",
        "condition": CONDITION, "biological_context": "Bladder organ bladder urothelial cell, supported imputed RNA track",
        "model": "AlphaGenome 2 ALL_FOLDS; installed SDK version frozen",
        "prediction": "Exact GRCh38 single-base substitution; 1-Mb variant-centered input with API boundary padding",
        "feature": "Signed recommended RNA_SEQ GeneMaskLFCScorer score on the exact source gene; native gene-specific strand-collapsed encode polyA plus paired RNA track; observed or imputed_supported",
        "reference_validation": "Ensembl response assembly must explicitly be GRCh38 and REF must match the returned plus-strand base",
        "comparator_models": "Frozen v04 EL-only and EL-plus-measured-mutant-transcript-RNA",
        "augmentation": "Frozen challenger logit plus intercept and nonnegative standardized mutation-RNA-effect coefficient",
        "fit": "Leave one patient out, purge I/L-equivalent held-out peptides and identical genomic variants from training, training-only mean and SD, mean patient-weighted logistic loss plus L2/(2*C)",
        "primary_C": .1, "sensitivity_C": [1, 10],
        "sensitivity_interpretation": "Prespecified regularization sensitivity results; no winner selected from held-out outcomes",
        "eligibility": "Prepared canonical SNV panel with measured RNA, EL4.1 rank and matching GRCh38 REF base. Prediction failure or unavailable exact target gene removes the unit from every arm before outcome joining. Require ten eligible units in every one of 24 patients.",
        "endpoint": "Published patient-specific pMHC multimer T-cell recognition; validation Sufficient and response 0/1 or no/yes, otherwise unresolved",
        "k": 10, "tie": "Original g2t-blinded-v1 SHA256 rule with this study ID",
        "uncertainty": "10000 paired patient bootstrap draws, seed 20261125; conservative bounds for unresolved exclusive nominations",
        "provenance": "Public IMPROVE data were previously inspected in this project. This is a new feature experiment on a reused cohort.",
    }
    save(OUT / "plan.json", plan)
    files = {"plan": OUT / "plan.json", "candidates": WORK / "candidates.json", "reference": WORK / "reference_audit.json",
             "preparation": WORK / "preparation_audit.json", "runner": Path(__file__),
             "condition_catalog": WORK / "condition_catalog.json", "api_preflight": WORK / "mutation_api_preflight.json",
             "preparer": Path(__file__).with_name("prepare_alphagenome2_improve.py"),
             "api_helpers": Path(__file__).with_name("alphagenome2_pilot.py"),
             "source_helpers": Path(__file__).with_name("run_public_neostim.py"),
             "outcome_helpers": Path(__file__).with_name("correct_public_neostim_calls.py"),
             "outcome_dependencies": Path(__file__).with_name("evaluate_public_neostim.py"),
             "scoring": Path(compare.__file__), "weights": ROOT / "handoff/blinded_comparison/weights.json"}
    save(OUT / "freeze.json", {"files": {name: {"path": str(path), "sha256": compare.digest(path)} for name, path in files.items()},
         "sdk_version": importlib.metadata.version("alphagenome"), "archive_sha256": SOURCE_SHA256,
         "analysis_package_versions": {package: importlib.metadata.version(package) for package in ("numpy", "scipy")},
         "reference_batch_hashes": audit["batch_hashes"]})
    print("Mutation pilot frozen before outcome joining")


def verify():
    data = compare.load(OUT / "freeze.json")
    for label, item in data["files"].items():
        if compare.digest(Path(item["path"])) != item["sha256"]:
            raise ValueError(f"Frozen input/code changed: {label}")
    for name, expected in data["reference_batch_hashes"].items():
        if compare.digest(WORK / "reference_batches" / name) != expected:
            raise ValueError("Reference batch changed")
    if data["sdk_version"] != importlib.metadata.version("alphagenome"):
        raise ValueError("AlphaGenome SDK version changed")
    for package, expected in data["analysis_package_versions"].items():
        if importlib.metadata.version(package) != expected:
            raise ValueError(f"Analysis package version changed: {package}")


def prediction(path, key):
    record = compare.load(path)
    if (record["variant"] != list(key) or record["freeze_sha256"] != compare.digest(OUT / "freeze.json")
            or record["condition"] != CONDITION):
        raise ValueError("Prediction cache provenance differs")
    for gene in record["genes"].values():
        compare.number(gene["value"], -math.inf, math.inf, "mutation score")
    return record


def predict():
    import grpc
    import numpy as np
    from alphagenome.data import genome
    from alphagenome.models.v2 import variant_scorers

    verify()
    model = api_client()
    catalog = model.supported_conditions()
    context = catalog[catalog["condition"] == CONDITION]
    if len(context) != 1 or "bladder urothelial" not in str(context.iloc[0]["biosample_name"]).lower():
        raise ValueError("Bladder urothelial context differs from plan")
    save(WORK / "selected_condition.json", json.loads(context.to_json(orient="records")))
    bad = {tuple(v) for v in compare.load(WORK / "reference_audit.json")["mismatching_variants"]}
    keys = sorted({variant_key(r) for r in candidates()} - bad)
    cache = WORK / "mutation_predictions"
    cache.mkdir(exist_ok=True)
    pending = []
    for key in keys:
        path = cache / f"{variant_ref(key)}.json"
        if path.exists():
            prediction(path, key)
        else:
            pending.append(key)
    lock = threading.Lock()
    next_start = [0.0]

    def request(key):
        for attempt in range(4):
            with lock:
                delay = max(0, next_start[0] - time.monotonic())
                if delay:
                    time.sleep(delay)
                next_start[0] = time.monotonic() + .2
            chrom, pos, ref, alt = key
            variant = genome.Variant(chromosome=chrom, position=pos, reference_bases=ref, alternate_bases=alt)
            try:
                scores = model.score_variant(interval=variant.reference_interval.resize(1048576), variant=variant,
                    condition=CONDITION, variant_scorers=[variant_scorers.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"]])[0]
                genes = {}
                if "gene_id" in scores.obs:
                    tracks = scores.var
                    keep = ((tracks["data_pipeline"] == "encode") & (tracks["Assay title"] == "polyA plus RNA-seq")
                            & (tracks["endedness"] == "paired") & (tracks["strand"] == ".")
                            & tracks["imputation_mode"].isin(["observed", "imputed_supported"]))
                    for i in range(scores.n_obs):
                        gene = scores.obs.iloc[i]
                        selected = scores[i:i+1, keep]
                        if selected.n_vars != 1:
                            raise ValueError("Expected one native gene-specific RNA effect track")
                        gene_id = str(gene["gene_id"]).split(".")[0]
                        value = float(np.asarray(selected.X).item())
                        compare.number(value, -math.inf, math.inf, "mutation score")
                        if gene_id in genes:
                            raise ValueError("Ambiguous predicted gene ID")
                        genes[gene_id] = {"value": value, "strand": str(gene["strand"]), "gene_name": str(gene["gene_name"])}
                    metadata = json.loads(scores[:, keep].var.to_json(orient="records"))
                else:
                    metadata = []
                record = {"variant": list(key), "condition": CONDITION,
                          "freeze_sha256": compare.digest(OUT / "freeze.json"), "genes": genes, "tracks": metadata}
                save(cache / f"{variant_ref(key)}.json", record)
                return
            except grpc.RpcError as exc:
                if exc.code() not in {grpc.StatusCode.RESOURCE_EXHAUSTED, grpc.StatusCode.UNAVAILABLE, grpc.StatusCode.DEADLINE_EXCEEDED} or attempt == 3:
                    raise RuntimeError(f"AlphaGenome transport failed: {exc.code().name}") from None
                time.sleep(10 * (attempt + 1))

    print(f"Verified cached variants {len(keys)-len(pending)}/{len(keys)}; requesting {len(pending)}", flush=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        futures = {pool.submit(request, key): key for key in pending}
        for completed, future in enumerate(as_completed(futures), 1):
            try:
                future.result()
            except Exception:
                for pending_future in futures:
                    pending_future.cancel()
                raise
            if completed % 20 == 0 or completed == len(pending):
                print(f"Mutation predictions {len(keys)-len(pending)+completed}/{len(keys)}", flush=True)


def features():
    verify()
    rows = candidates()
    bad = {tuple(v) for v in compare.load(WORK / "reference_audit.json")["mismatching_variants"]}
    eligible, exclusions, receipts = [], Counter(), {}
    for row in rows:
        key = variant_key(row)
        if key in bad:
            exclusions["reference_mismatch"] += 1
            continue
        path = WORK / "mutation_predictions" / f"{variant_ref(key)}.json"
        data = prediction(path, key)
        receipts[path.name] = compare.digest(path)
        gene = data["genes"].get(row["gene_id"])
        if gene is None:
            exclusions["exact_target_gene_unavailable"] += 1
            continue
        eligible.append({**row, "mutation_rna_effect": gene["value"]})
    counts = Counter(r["patient"] for r in eligible)
    if len(counts) != 24 or min(counts.values()) < 10:
        raise ValueError("Complete top-ten budget unavailable for every patient")
    save(WORK / "complete_features.json", eligible)
    save(OUT / "feature_receipt.json", {"freeze_sha256": compare.digest(OUT / "freeze.json"),
         "input_candidates": len(rows), "eligible_candidates": len(eligible), "patients": dict(counts),
         "exclusions": exclusions, "prediction_hashes": receipts,
         "features_sha256": compare.digest(WORK / "complete_features.json"), "outcome_join_started": False})
    print(f"Feature-complete candidates {len(eligible)}/{len(rows)} in {len(counts)} patients; exclusions {dict(exclusions)}")


def calls(records):
    expected = {r["unit_ref"] for r in records}
    values = defaultdict(set)
    with ZipFile(SOURCE) as archive, archive.open(SOURCE_CALLS) as raw:
        reader = csv.DictReader(io.TextIOWrapper(raw), delimiter="\t")
        for row in reader:
            key = exact_key(row)
            if key is None:
                continue
            ref = "u_" + compare.sha(compare.canonical(key))[:32]
            if ref not in expected:
                continue
            if row["validation"] != "Sufficient":
                value = "indeterminate"
            elif row["response"] in {"1", "yes"}:
                value = "positive"
            elif row["response"] in {"0", "no"}:
                value = "negative"
            else:
                value = "indeterminate"
            values[ref].add(value)
    return {ref: next(iter(values[ref])) if len(values[ref]) == 1 else "indeterminate" for ref in expected}


def top_ten(rows, arm):
    return sorted(rows, key=lambda r: (-r["scores"][arm], compare.sha(compare.canonical(
        ["g2t-blinded-v1", STUDY, r["patient"], r["unit_ref"]])), r["unit_ref"]))[:10]


def evaluate():
    import numpy as np
    from scipy.optimize import minimize
    from scipy.special import expit, logit

    verify()
    receipt = compare.load(OUT / "feature_receipt.json")
    if receipt["features_sha256"] != compare.digest(WORK / "complete_features.json"):
        raise ValueError("Frozen feature table changed")
    for name, expected in receipt["prediction_hashes"].items():
        if compare.digest(WORK / "mutation_predictions" / name) != expected:
            raise ValueError("Prediction changed after feature freeze")
    records = compare.load(WORK / "complete_features.json")
    weights = compare.models()
    for row in records:
        row["scores"] = compare.rank_scores(weights, row["el_percentile"], row["measured_rna_tpm"])
    save(OUT / "outcome_access.json", {"feature_receipt_sha256": compare.digest(OUT / "feature_receipt.json"),
                                      "purpose": "Start planned patient-held-out fitting and evaluation"})
    labels = calls(records)
    save(WORK / "locked_calls.json", labels)
    patients = sorted({r["patient"] for r in records})
    folds, nominations = [], []
    for patient in patients:
        test = [r for r in records if r["patient"] == patient]
        peptides = {r["peptide"].replace("I", "L") for r in test}
        variants = {variant_key(r) for r in test}
        train = [r for r in records if r["patient"] != patient and labels[r["unit_ref"]] in compare.INTERPRETABLE
                 and r["peptide"].replace("I", "L") not in peptides and variant_key(r) not in variants]
        if not train:
            raise ValueError("No eligible training rows")
        raw = np.array([r["mutation_rna_effect"] for r in train])
        mean, scale = float(raw.mean()), float(raw.std()) or 1.0
        x = (raw-mean)/scale
        offset = logit([r["scores"]["challenger"] for r in train])
        y = np.array([labels[r["unit_ref"]] == "positive" for r in train], dtype=float)
        sizes = Counter(r["patient"] for r in train)
        sample_weights = np.array([1 / sizes[r["patient"]] for r in train])
        sample_weights /= sample_weights.sum()
        fitted = {}
        for arm, strength in zip(ARMS[2:], [.1, 1, 10]):
            def objective(beta):
                eta = offset + beta[0] + beta[1] * x
                return float(np.dot(sample_weights, np.logaddexp(0, eta) - y * eta)
                             + np.dot(beta, beta) / (2 * strength))
            fit = minimize(objective, np.zeros(2), bounds=[(None, None), (0, None)], method="L-BFGS-B")
            if not fit.success:
                raise ValueError("Augmentation optimizer failed")
            fitted[arm] = fit.x.tolist()
            for row in test:
                feature = (row["mutation_rna_effect"] - mean) / scale
                row["scores"][arm] = float(expit(logit(row["scores"]["challenger"])
                                                 + fit.x[0] + fit.x[1] * feature))
        selected, counts = {}, {}
        for arm in ARMS:
            selected[arm] = {r["unit_ref"] for r in top_ten(test,arm)}
            counts[arm] = dict(Counter(labels[ref] for ref in selected[arm]))
            nominations.extend({"patient":patient,"arm":arm,"unit_ref":ref} for ref in sorted(selected[arm]))
        bounds = {}
        for arm in ARMS[2:]:
            bounds[arm] = {}
            for comparator in ARMS[:2]:
                new_only = selected[arm] - selected[comparator]
                old_only = selected[comparator] - selected[arm]
                gain = (sum(labels[u] == 'positive' for u in new_only)
                        - sum(labels[u] == 'positive' for u in old_only))
                bounds[arm][comparator] = [
                    gain - sum(labels[u] not in compare.INTERPRETABLE for u in old_only),
                    gain + sum(labels[u] not in compare.INTERPRETABLE for u in new_only),
                ]
        folds.append({"patient":patient,"test_rows":len(test),"training_rows":len(train),"fit":fitted,
                      "arm_status_counts":counts,"gain_bounds":bounds})
    comparisons = {}
    for arm in ARMS[2:]:
        comparisons[arm] = {}
        for comparator in ARMS[:2]:
            gains = [f['arm_status_counts'][arm].get('positive', 0)
                     - f['arm_status_counts'][comparator].get('positive', 0) for f in folds]
            samples = np.random.default_rng(20261125).choice(
                gains, size=(10000, len(patients)), replace=True).mean(axis=1)
            comparisons[arm][comparator] = {
                "extra_confirmed_hits": sum(gains), "mean_gain": float(np.mean(gains)),
                "paired_patient_bootstrap_95": np.quantile(samples, [.025, .975]).tolist(),
                "patient_better_tied_worse": [sum(g > 0 for g in gains), sum(g == 0 for g in gains), sum(g < 0 for g in gains)],
                "total_gain_bounds": [sum(f['gain_bounds'][arm][comparator][i] for f in folds) for i in range(2)],
            }
    totals = {arm: dict(sum((Counter(f['arm_status_counts'][arm]) for f in folds), Counter())) for arm in ARMS}
    save(OUT / "evaluation.json", {"patients":len(patients),"candidates":len(records),"k":10,
        "scope":"Retrospective reused cohort, patient-held-out mutation-specific pilot",
        "arm_status_counts":totals,"comparisons":comparisons,"per_patient":folds,"nominations":nominations,
        "freeze_sha256":compare.digest(OUT/'freeze.json'),"feature_receipt_sha256":compare.digest(OUT/'feature_receipt.json')})
    print(json.dumps({"totals":totals,"primary":comparisons['mutation_ag2']}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("reference", "freeze", "predict", "features", "evaluate"))
    args = parser.parse_args()
    try:
        {"reference": reference, "freeze": freeze, "predict": predict,
         "features": features, "evaluate": evaluate}[args.step]()
    except (ValueError, FileNotFoundError) as exc:
        raise SystemExit(str(exc)) from None


if __name__ == "__main__":
    main()
