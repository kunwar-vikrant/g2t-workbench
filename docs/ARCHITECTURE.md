# Architecture and validation plan

## Boundary of the MVP

G2T v0.2 is an auditable prioritization layer. It accepts pseudonymized, normalized research features;
validates required evidence; applies explicit gates and weights; builds a diverse portfolio; and returns
the complete decision trace. It does not call variants, infer peptide sequences, design a drug product,
recommend treatment, or replace laboratory and clinical review.

## Components

```text
Validated sequencing workflows
           |
           v
  Versioned adapter layer ---- reference and tool provenance
           |
           v
  Payload validation --------- consent, sample evidence, ranges, HLA consistency
           |
           v
  Candidate scoring ---------- evidence, presentation, coverage, biology, safety
           |
           v
  Portfolio optimizer -------- HLA, clone and event diversity; redundancy penalty
           |
           v
  Research API and UI -------- ranked evidence, exclusions, uncertainty, audit record
```

The deterministic score is deliberately simple. It is a transparent comparator and a data-contract
test, not a claimed biological model. Learned models can be introduced only after a locked validation
dataset, pre-specified endpoints, subgroup analysis, and probability calibration are in place.

Version 0.2 uses strict contracts and nullable inputs. Artifact digests and feature claims are checked in
an operator-controlled directory before review eligibility is granted. Binding and presentation are separate
inputs. Missing values contribute no positive score and incur maximum risk penalties when applicable.
See `EVIDENCE_CONTRACT.md` for the exact contract and its limits.

The evaluation path freezes feature predictions before joining experimental outcomes, with exact
case/candidate/peptide matching. It supports complete case payloads and incomplete published assay panels.
Patient-cluster confidence intervals, per-patient top-k results, HLA subgroups, and baseline comparisons
are reported. HCC1395 is a development fixture. Original TESLA Table S4 is an external retrospective
experimental benchmark; a partial-feature run cannot validate the full pipeline or patient outcomes.

## Model-development sequence

1. **Baseline:** Compare the deterministic policy to pVACtools outputs and expert selections.
2. **Retrospective study:** Use versioned, consented cohorts with measured peptide presentation or
   T-cell assay outcomes. Split by patient and institution, never by candidate peptide alone.
3. **External validation:** Freeze the model and test it at sites absent from training.
4. **Prospective silent evaluation:** Generate predictions without influencing treatment decisions.
5. **Interventional research:** Proceed only under ethics, regulatory, manufacturing, and clinical
   governance appropriate to the jurisdiction and modality.

Recommended metrics include ranking enrichment, calibration error, sensitivity at a fixed laboratory
validation budget, HLA-stratified performance, ancestry-stratified performance, inter-site robustness,
and time from specimen acceptance to reviewed candidate slate.

## Safety principles

- Gate before rank: unsafe or weakly supported candidates cannot be rescued by a high aggregate score.
- Preserve missingness: missing evidence is not zero and is never favorable evidence.
- Separate prediction from evidence: literature retrieval, model prediction, and direct assay results are
  recorded independently.
- Require human sign-off at case acceptance, candidate review, laboratory release, and clinical handoff.
- Treat germline findings, incidental findings, and re-identification risk under separate policies.
- Store raw genomes in institution-controlled systems; move computation to data where possible.

## Extension strategy

Rare-disease, pharmacogenomic, individualized RNA, and infectious-disease modules should reuse identity,
consent, provenance, security, reporting, and workflow infrastructure. They must not reuse the cancer
candidate score. Each medical question requires its own evidence model, safety gates, validation endpoint,
and regulatory route.
