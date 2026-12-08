from html import escape


def render_html(report):
    """Standalone, escaped report; no network resources or executable scripts."""
    def show(value):
        if value is None:
            return "Not assessable"
        return escape(f"{value:.4f}" if isinstance(value, float) else str(value))
    metrics = report["metrics_assayed_only"]
    table = "<p>No assayed outcomes: ranking performance cannot be assessed.</p>"
    if metrics:
        table = "<table><tr><th>Screened-only metric</th><th>Model, all assayed rows</th><th>Model, expression-paired rows</th><th>Expression, paired rows</th></tr>"
        expression = report["baselines"].get("expression", {})
        base = expression.get("baseline_metrics", {})
        paired = expression.get("model_on_same_rows", {})
        for name in ("auroc", "average_precision", "macro_precision_at_k", "macro_recall_at_k"):
            table += f"<tr><td>{escape(name)}</td><td>{show(metrics[name])}</td><td>{show(paired.get(name))}</td><td>{show(base.get(name))}</td></tr>"
        table += "</table><p>Check baseline coverage in the JSON report. Baseline comparisons and paired model metrics use exactly the same available rows.</p>"
    coverage = report["full_cohort_top_k"]
    purpose = "SYNTHETIC SOFTWARE REHEARSAL — NOT BIOLOGICAL EVIDENCE" if report["purpose"] == "software_rehearsal" else "RESEARCH ASSAY EVALUATION — NOT CLINICAL VALIDATION"
    warnings = "".join("<li>" + escape(w) + "</li>" for w in report["warnings"])
    return f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>Fixed model cohort evaluation</title><style>
body{{font:16px/1.55 system-ui,sans-serif;max-width:960px;margin:40px auto;padding:0 24px;color:#182333}}
h1,h2{{line-height:1.2}}.notice{{background:#fff3d7;border-left:5px solid #ad6500;padding:16px}}
table{{width:100%;border-collapse:collapse}}th,td{{padding:10px;text-align:left;border-bottom:1px solid #ddd}}
th{{background:#edf1f5}}code{{overflow-wrap:anywhere}}li{{margin:8px 0}}</style>
<h1>Fixed model cohort evaluation</h1><p class="notice">{purpose}</p>
<p>The saved model was applied without retraining. Higher model outputs are research priorities, not probabilities of treatment success.</p>
<h2>Outcome coverage</h2><p>{show(report['assayed_count'])} of {show(report['all_candidate_count'])} candidates have assay labels;
{show(report['unknown_count'])} remain unknown. Missing-outcome policy: <code>{escape(report['missing_outcomes_policy'])}</code>.</p>
<h2>Assayed subset</h2>{table}
<h2>Top {show(report['top_k'])} per patient from all candidates</h2>
<p>{show(coverage['selected'])} selections: {show(coverage['observed_positives'])} observed positives and {show(coverage['unknown'])} unknown outcomes.
Without assigning unknown labels, selection precision is bounded by {coverage['precision_bounds'][0]:.1%}–{coverage['precision_bounds'][1]:.1%}.</p>
<h2>How to interpret this</h2><ul>{warnings}</ul>
<h2>Provenance</h2><p>Run: <code>{escape(report['run_id'])}</code><br>
Model SHA-256: <code>{escape(report['model_digest'])}</code><br>
Frozen predictions SHA-256: <code>{escape(report['frozen_prediction_digest'])}</code></p>
<p>The JSON report contains per-patient metrics, calibration, paired confidence intervals and feature QC.
No research partner, independent blinding or patient benefit is established by this report.</p></html>"""
