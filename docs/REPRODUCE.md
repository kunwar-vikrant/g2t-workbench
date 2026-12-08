# Reproduce the workbench and review the results

This snapshot contains the source, synthetic fixtures, report summaries, selected frozen model weights, and source provenance. Historical reports describe the experiments as originally run. Some link to local-only artifacts. The archived results are retrospective research findings.

## Run from a clean checkout

From the repository root, use Python 3.12 for the full test suite. The workbench itself needs Python 3.11 or newer and runs on the standard library.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r scripts/requirements-research.txt
make test
make demo
mkdir -p work
python handoff/blinded_comparison/demo.py work/blinded-demo-first-run
make serve
```

Open `http://127.0.0.1:8787` and load the synthetic demo. The comparison rehearsal creates its own run directory. Use a new directory for each run. The [lab protocol](../handoff/blinded_comparison/protocol.txt) and [instructions](../handoff/blinded_comparison/lab_instructions.txt) explain the frozen scoring, blinding, and assay return format.

## Findings index

| Study or experiment | Result | Archived record |
| --- | --- | --- |
| TESLA and HCC1395 | TESLA recovered 13 assay-positive records in 60 nominations versus 10 for binding alone. HCC1395 checks concordance with computational tiers. | [v0.2 validation](../outputs/research_validation_v02.md) |
| NCI mutation-window experiment | Screened-only exploratory AUROC 0.850 and average precision 0.057. Calibration overpredicted response. | [NCI report](../outputs/nci_research_report.md) |
| Human and canine public sources | Human recognition, canine presentation/binding, and canine expression evidence were tracked as distinct endpoints. No independent canine tumor T-cell validation was established. | [Public data report](../outputs/public_validation_20261123/report.html), [independent validation](../outputs/independent_validation_20261123/report.html), [patient-linked validation](../outputs/patient_linked_validation_20261123/report.html) |
| Provider review and v04 | Provider 0/1 labels came from experimental assays. HLA restrictions were inferred. An extrapolation failure in v03 motivated a bounded EL-plus-measured-RNA challenger. | [Provider review](../outputs/provider_review_20261123/report.html), [v04 report](../outputs/assay_development_v04_20261123/report.html) |
| AlphaGenome 2 | Reference activity in seven NEO-STIM patients and mutation effects in 24 IMPROVE patients left top-ten recovery unchanged versus measured RNA (18/70 and 12/240 respectively). | [NEO-STIM pilot](../outputs/alphagenome2_pilot_20261125/result_summary.json), [IMPROVE pilot](../outputs/alphagenome2_improve_20261125/result_summary.json) |
| Peptide chemistry follow-up | Hydropathy and aromatic fraction increased confirmed top-ten hits from 12/240 to 16/240 in nested bladder evaluation and from 18/70 to 20/70 in bladder-to-NEO-STIM transfer. Both evaluations reused previously inspected public cohorts. | [Experiment and failure analysis](../outputs/central_peptide_ranker_20261125/research_report.txt), [frozen transfer model](../outputs/central_peptide_ranker_20261125/transfer_lock.json) |
| External cohort qualification | No fresh cohort qualified for the same comparison. BNT221 lacks matched tumor RNA in the public candidate table. CheckMate 153 has outstanding RNA coverage and eligibility gaps. | [Source audit](../outputs/fresh_peptide_external_20261125/research_report.txt), [CheckMate 153 readiness](../outputs/checkmate153_20261124/readiness.json) |

## Replay historical research

The [restricted input handoff](RESTRICTED_INPUTS.md) lists the provider files, their checksums, and the original run artifacts that researchers need for an authorized replay.

1. **TESLA.** Obtain the original Table S4 using the source URL and SHA-256 in the [validation report](../outputs/research_validation_v02.md). Install `scripts/requirements-validation.txt` in a research environment and run the report’s `prepare` and `evaluate` commands with new output paths. The report also identifies the pVACtools revision and source files for HCC1395.
2. **NCI, IMPROVE, and canine data.** Follow [the research workflow](RESEARCH_WORKFLOW.md) and the source manifests in `outputs/`. Run `PYTHONPATH=src python scripts/fetch_independent_sources.py` to obtain and check the original IMPROVE and canine archives. The other `scripts/fetch_*_sources.py` commands cover additional source sets. Check source access and reuse terms independently.
3. **Provider and v04.** Follow the [provider run notes](../outputs/provider_review_20261123/README.txt) and [v04 run notes](../outputs/assay_development_v04_20261123/README.txt). Supply the original provider archive and environment export through approved access. Set `G2T_PROVIDER_ARCHIVE` to the authorized archive path when preparing the v04 cache. Exact replay also depends on earlier v03 split and row-level intermediates. The archived reports can be reviewed on their own.
4. **NEO-STIM, AlphaGenome, and peptide follow-up.** Use `run_public_neostim.py`, `rerun_public_neostim_full.py`, `prepare_alphagenome2_improve.py`, and the two AlphaGenome pilot runners to rebuild upstream inputs. Follow the [NEO-STIM run notes](../outputs/alphagenome2_pilot_20261125/RUN.txt) and [IMPROVE run notes](../outputs/alphagenome2_improve_20261125/RUN.txt). The recorded AlphaGenome environment used Python 3.14, `alphagenome==2.0.0`, `numpy==2.5.5`, `scipy==1.18.1`, and `openpyxl==3.1.5`. Supply your own authorized API key in the environment. With the pilot inputs and predictions rebuilt, the follow-up scripts are `investigate_ag2_and_reweight_rna.py`, `test_central_peptide_recognition.py`, and `verify_central_peptide_experiment.py`.
5. **Fresh cohort audit.** The [qualification record](../outputs/fresh_peptide_external_20261125/qualification.json) records public source URLs, fingerprints, and missing fields. The retained model locks and qualification protocol document the comparison to run once an eligible cohort is available.

Keep original artifacts intact. Some historical scripts use fixed paths and refuse to overwrite existing results. Use a separate checkout, review their input and output paths, and move archived reports aside in that checkout where needed. Exact replay requires the original input versions, predictor outputs, and prior run dependencies. A changed source hash or unavailable API track needs to be documented as a new run.

Put downloaded and access-controlled inputs, local caches, and API credentials under `work/` or outside the checkout. Repository `.gitignore` excludes `work/` and new generated results by default. Source redistribution rights are governed by the original data providers. The repository omits provider archives, raw or row-level patient data, personal correspondence, and local credentials.
