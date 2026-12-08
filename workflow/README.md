# Sequencing workflow integration contract

The executable MVP starts at a normalized candidate-feature payload. Raw sequencing is intentionally
kept behind a versioned adapter boundary because clinical laboratories must choose validated tools,
references, quality thresholds, and infrastructure.

An upstream implementation should consume `schemas/sequencing-manifest.schema.json` and emit candidates
matching `schemas/case.schema.json` after these stages:

1. Sample identity, checksum, contamination, coverage, and assay QC.
2. Alignment against GRCh38 with explicit reference-bundle versions; retain a pangenome-compatible path.
3. Tumor/matched-normal SNV and indel calling, including a technically matched panel of normals.
4. Copy-number, structural-variant, fusion, and tumor-specific splice-event calling.
5. Tumor RNA quantification and mutant-allele expression.
6. High-resolution HLA class I and II typing with tool concordance checks.
7. Clonality and cancer-cell-fraction inference, preferably across multiple tumor regions or timepoints.
8. Neoantigen generation and presentation prediction using a version-pinned tool suite such as pVACtools.
9. Normal-proteome similarity, normal-tissue expression, and manufacturability feature generation.
10. Independent variant confirmation and expert review before any laboratory or clinical use.

Every adapter must emit:

- Tool name, version, container digest, command template, and reference-bundle digest.
- Input and output checksums.
- Per-stage QC metrics and pass/warn/fail state.
- A machine-readable mapping from source fields to G2T normalized features.
- Missingness indicators. Missing measurements must never be silently converted to favorable scores.

No raw-sequencing adapter is represented as clinically validated by this repository.
