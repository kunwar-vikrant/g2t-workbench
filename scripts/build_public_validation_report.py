"""Readable report from the immutable human replay and canine source audit."""
from __future__ import annotations

from html import escape
import json
from pathlib import Path


ROOT = Path("outputs/public_validation_20261123")


def main():
    human = json.loads((ROOT / "human_reproduction.json").read_text())
    canine = json.loads((ROOT / "canine_data_audit.json").read_text())
    manifest = json.loads((ROOT / "download_manifest.json").read_text())
    observations = sum(row["taa_unique_peptides"] for row in canine["presentation_tables"])
    counting = {"paper_reported_peptides": 273, "per_experiment_peptide_observations": observations,
                "globally_unique_peptide_sequences": canine["taa_union_peptide_count"],
                "unique_source_gene_labels": canine["taa_union_gene_label_count"],
                "reported_273_matches_per_experiment_sum": observations == 273,
                "reported_273_is_not_global_unique_sequence_count": observations != canine["taa_union_peptide_count"],
                "explanation": "The source audit's strict union comparison is false because the union has 243 distinct sequences. The per-immunopurification peptide counts sum to 273. This is a denominator/counting-unit distinction, not evidence of vaccine activity."}
    with (ROOT / "canine_counting_interpretation.json").open("x") as stream:
        json.dump(counting, stream, indent=2, allow_nan=False)
        stream.write("\n")
    hm, baseline = human["metrics_assayed_only"], human["expression_baseline_assayed_only"]
    metrics = "".join(f"<tr><td>{label}</td><td>{hm[key]:.6f}</td><td>{baseline[key]:.6f}</td></tr>" for key, label in (
        ("auroc", "AUROC"), ("average_precision", "Average precision"),
        ("macro_precision_at_k", "Mean patient precision, top 10"), ("macro_recall_at_k", "Mean patient recall, top 10")))
    dog_rows = "".join(f"<tr><td>{r['data_file']}</td><td>{r['rows']:,}</td><td>{r['unique_sequences_8_to_14']:,}</td>"
                       f"<td>{r['source_annotated_human_shared_sequences']:,}</td><td>{r['shared_fraction_of_8_to_14_sequences']:.1%}</td></tr>"
                       for r in canine["presentation_tables"])
    sources = "".join(f"<tr><td>{escape(r['filename'])}</td><td><a href='{escape(r['url'], quote=True)}'>Original source</a></td>"
                      f"<td>{r['size_bytes']:,}</td><td><code>{r['sha256']}</code></td></tr>" for r in manifest["files"])
    blockers = "".join("<li>" + escape(reason) + "</li>" for reason in canine["saved_model_compatibility"]["blockers"])
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>Public human and canine cancer data validation</title><style>
body{{font:16px/1.55 system-ui,sans-serif;max-width:1100px;margin:36px auto;padding:0 24px;color:#1d2939}}
h1,h2{{line-height:1.2}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{padding:10px;border-bottom:1px solid #d0d5dd;text-align:left}}
th{{background:#eef2f6}}.notice{{background:#fff3d6;border-left:5px solid #b56b00;padding:16px}}
code{{overflow-wrap:anywhere}}.sources{{overflow-x:auto}}a{{color:#1557a4}}li{{margin:7px 0}}</style>
<h1>Public human and canine cancer data validation</h1><p>Run date: 23 November 2026.</p>
<p class="notice"><strong>Real downloaded data, limited validation.</strong> Human model results were reproduced on an already-inspected cohort.
Canine experimental data were audited, but are not compatible with validating the human model. No patient treatment, vaccine construction,
new laboratory experiment or clinical validation was performed.</p>
<h2>What was fetched and run</h2><p>{manifest['source_artifacts']} source artifacts were downloaded or reverified: one human NCI test table,
five original canine tumor-peptide spreadsheets, and 11 canine glioma gene-expression files. Original sources remain unchanged.
The model was not retrained and the original registry was not modified.</p>
<h2>Human cancer results</h2><p>The re-downloaded NCI table contains {human['candidate_count']:,} mutation windows from {human['patients']} patients.
There are {human['assayed_count']:,} experimentally annotated records, including {hm['positive_count']} positives;
{human['unknown_count']:,} unscreened records remain unknown. Recomputed predictions match the saved scores exactly
(maximum absolute difference {human['max_absolute_difference_from_original_predictions']}). AUROC/AP/Brier agree with scikit-learn.</p>
<table><tr><th>Screened-only metric</th><th>Saved model</th><th>Expression-only baseline</th></tr>{metrics}</table>
<p>This is a numerical reproduction, <strong>not a new independent external test</strong>. The original analysis needed a post-freeze outcome-schema
amendment. The model's mean output was {human['mean_model_output']:.2%}, compared with {human['observed_positive_fraction']:.2%} observed positives;
probability calibration does not transfer reliably. These values are not treatment-success probabilities.</p>
<h2>Canine tumor-peptide data</h2><p>The five immunopurification experiments cover four tumor subjects (one sampled with two antibody methods),
with {canine['total_peptide_rows']:,} observed peptide rows and {canine['unique_peptides_across_tables']:,} distinct sequences across files.
All peptide rows passed canonical-alphabet, 8–30 amino-acid and recorded-length checks. Cross-sheet membership checks passed.</p>
<table><tr><th>Source table</th><th>Rows, 8–30 aa</th><th>Unique 8–14 aa sequences</th><th>Source-annotated human-shared sequences</th><th>Shared fraction, 8–14 aa</th></tr>{dog_rows}</table>
<p>The TAA sheets contain {counting['per_experiment_peptide_observations']} peptide observations summed across experiments and
{counting['globally_unique_peptide_sequences']} globally distinct sequences, with {counting['unique_source_gene_labels']} distinct gene labels.
The paper's 273 peptide count matches the per-experiment sum; its 179 gene count matches the gene union.
The strict union comparison in the audit JSON is false because 243 and 273 are different counting units, not interchangeable totals.</p>
<p>The two Lola antibody methods share {canine['lola_two_antibody_methods']['intersection']} sequences (Jaccard
{canine['lola_two_antibody_methods']['jaccard']:.3f}). This is descriptive method overlap, not independent patients or treatment benefit.
The 11 separate glioma panel files each yielded 814 count probes and matched repository MD5s. They are HTML-wrapped NanoString count files,
not whole-exome or RNA-seq mutation data. No normalization or treatment-effect estimate was fabricated.</p>
<h2>Why a canine model accuracy score was not produced</h2><ul>{blockers}</ul>
<p>Mass-spectrometry detection means a peptide was observed as presented. It does not supply experimentally tested T-cell negatives,
prove tumor-specific mutation status, establish normal-tissue safety or demonstrate vaccine efficacy. The human HLA annotations in shared-peptide
sheets are not the individual dog's DLA restriction. No human-trained score was passed off as canine validation.</p>
<h2>Independent human data search</h2><p>The NeoRanking/HiTIDE source was investigated, but the author-linked mutation table could not be acquired
in this environment (empty landing-page response and HTTP 403 from the discovered file endpoint). No inaccessible file was used or substituted.
The paper places raw HiTIDE WES/RNA-seq under controlled EGA access. A matching, independently assayed cohort with permitted access is still needed
for new model validation. No credentials or access restrictions were bypassed.</p>
<h2>Primary sources and licenses</h2><ul>
<li><a href="https://doi.org/10.1038/s43018-021-00197-6">Gartner et al., Nature Cancer 2021</a> and NIH Figshare test file 26040932 (CC BY 4.0; Jared Gartner).</li>
<li><a href="https://doi.org/10.1016/j.isci.2026.115975">Kaabinejadian et al., iScience 2026</a>, original Data S2–S6 (CC BY-NC-ND 4.0; unchanged files, noncommercial research analysis).</li>
<li><a href="https://doi.org/10.1136/jitc-2025-011817">Carrera-Justiz et al., JITC 2025</a>;
<a href="https://doi.org/10.7910/DVN/5ZECKM">Harvard Dataverse gene-panel source</a> (CC0 1.0).</li>
<li><a href="https://doi.org/10.1016/j.immuni.2023.09.002">Müller et al., Immunity 2023</a>, inspected for a new human cohort; unavailable mutation file not used.</li></ul>
<h2>Evidence files</h2><p><a href="human_reproduction.json">Human results</a> · <a href="canine_data_audit.json">Canine audit</a> ·
<a href="canine_counting_interpretation.json">Counting-unit interpretation</a> · <a href="download_manifest.json">Download manifest</a></p>
<div class="sources"><table><tr><th>Unchanged source file</th><th>Download</th><th>Bytes</th><th>SHA-256</th></tr>{sources}</table></div>
<p><strong>Conclusion:</strong> The human software result is reproducible. The canine source datasets pass specified data checks and reproduce
descriptive published counts, but the current model is not validated for dogs. Neither analysis establishes a personalized cure.</p></html>"""
    with (ROOT / "report.html").open("x", encoding="utf-8") as stream:
        stream.write(html)
    print("Saved " + str(ROOT / "report.html"))


if __name__ == "__main__":
    main()
