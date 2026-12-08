"""Independent numerical checks and the full automated regression suite."""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.special import expit
from sklearn.metrics import average_precision_score, roc_auc_score, brier_score_loss

from g2t.contracts import load_json
from g2t.pipeline import model_fingerprint
from g2t.research.registry import Registry, digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError("output exists")
    registry = Registry(args.registry)
    try:
        integrity = registry.verify()
        frozen = registry.get_object("nci-window-test-01", "predictions")
        model = registry.get_object(frozen["model_id"], "model")
        report = registry.get_object("nci-window-test-01-screened-evaluation", "evaluation")
        assert digest(frozen) == report["frozen_prediction_digest"]
        assert digest(model) == frozen["model_digest"]
        assert not set(model["fit_patients"]) & set(model["calibration_patients"])
        # Rebuild the design matrix and equation directly, without using the
        # model's feature/preprocessing/prediction functions.
        x = []
        for row in frozen["predictions"]:
            sequence = row["peptide"]
            values = []
            for feature in model["feature_names"]:
                if feature == "sequence_length":
                    value = len(sequence)
                elif feature == "hydrophobic_fraction":
                    value = len([aa for aa in sequence if aa in "ACFILMVWY"]) / len(sequence)
                else:
                    value = row["features"][feature]
                    if value is not None and feature in {"binding_ic50_nm", "expression_tpm"}:
                        value = np.log1p(value)
                values.append(np.nan if value is None else value)
            x.append(values)
        x = np.asarray(x)
        pre = model["weights"]["preprocessing"]
        expanded = np.column_stack([np.where(np.isnan(x), pre["medians"], x), np.isnan(x).astype(float)])
        standardized = (expanded - pre["mean"]) / pre["scale"]
        linear = standardized @ model["weights"]["coefficients"] + model["weights"]["intercept"]
        p = expit(linear * model["calibration"]["slope"] + model["calibration"]["intercept"])
        saved = np.array([r["probability"] for r in frozen["predictions"]])
        assert np.allclose(p, saved, rtol=0, atol=1e-12)
        with (args.registry / "sources" / frozen["source_sha256"]).open(newline="") as stream:
            raw = list(csv.DictReader(stream, delimiter="\t"))
        outcomes = {f"nci-row-{i:06d}": r["Screening Status"].strip() for i, r in enumerate(raw, 2)}
        assert set(outcomes) == {r["record_id"] for r in frozen["predictions"]}
        paired = [(r, outcomes[r["record_id"]]) for r in frozen["predictions"] if outcomes[r["record_id"]] != "unscreened"]
        assert all(status in {"0", "1"} for _, status in paired)
        y = np.array([int(status) for _, status in paired])
        scores = np.array([r["probability"] for r, _ in paired])
        reference = {"auroc": float(roc_auc_score(y, scores)), "average_precision": float(average_precision_score(y, scores)),
                     "brier_score": float(brier_score_loss(y, scores)), "mean_predicted_probability": float(scores.mean()),
                     "observed_prevalence": float(y.mean()),
                     "test_prevalence_constant_brier_descriptive_only": float(y.mean() * (1-y.mean()))}
        assert abs(reference["auroc"]-report["metrics_screened_only"]["auroc"]) <= 1e-6
        assert abs(reference["average_precision"]-report["metrics_screened_only"]["average_precision"]) <= 1e-12
        assert abs(reference["brier_score"]-report["calibration_screened_only"]["brier_score"]) <= 1e-12
        assert len(raw)-len(y) == report["unassayed_records"]
        old = load_json(Path("outputs/tesla_v02_release_frozen.json").read_text())
        assert old["model_fingerprint"] == model_fingerprint()
        log = io.StringIO()
        suite = unittest.defaultTestLoader.discover("tests")
        result = unittest.TextTestRunner(stream=log, verbosity=1).run(suite)
        checks = {"registry_integrity": integrity, "frozen_prediction_digest": digest(frozen),
                  "manual_equation_max_absolute_error": float(np.max(np.abs(p-saved))),
                  "sklearn_reference_metrics": reference, "original_v02_core_unchanged": True,
                  "fit_calibration_patients_disjoint": True,
                  "tests_run": result.testsRun, "failures": len(result.failures), "errors": len(result.errors),
                  "skips": [reason for _, reason in result.skipped],
                  "checks_passed": result.wasSuccessful() and not result.skipped,
                  "scope": "software and numeric regression checks, not biological or clinical validation"}
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(checks, stream, indent=2, allow_nan=False)
            stream.write("\n")
        print(log.getvalue())
        print(json.dumps(checks, indent=2))
        if not checks["checks_passed"]:
            raise SystemExit(1)
    finally:
        registry.close()


if __name__ == "__main__":
    main()
