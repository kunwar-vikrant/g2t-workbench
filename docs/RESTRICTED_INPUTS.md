# Researcher access and provider replay

The aggregate reports and fitted weights are in this repository. Obtain the provider archive, environment export, and patient-level run artifacts through a channel approved by the data provider. When requesting access, identify the researchers who will receive the files, the retrospective analysis they will run, and the storage and access controls they will use. Ask whether the provider can grant access to the original release or supply a controlled workspace for replay.

## Identify the original inputs

| Input | SHA-256 of the original file |
| --- | --- |
| Provider assay archive (ZIP) | `0ecdcdf7bce3818b849cec0c26d12601f88d4b32d7acd6091c4d1d9747f0ebe5` |
| Provider environment export (YAML) | `3d9e7827b3b449e16ce67ba1eeb8ddbf3b0009a0da59cbaa2d87a2adbd0f0609` |

The replay treats the YAML as dependency provenance and parses it as text. Install the repository's pinned research dependencies as described in [the reproduction guide](REPRODUCE.md).

For the provider analysis, also obtain the original frozen run directory at `outputs/patient_linked_validation_20261123/human_model_02/`. It needs its original `freeze.json`, the files named in that freeze record (plan, split audit, development CV, models, and predictions), and `joined_outcomes.json` for evaluation. The evaluator verifies the frozen artifacts. Use the source fetcher in the reproduction guide for the public IMPROVE archive.

For the later v04 run, also obtain the authorized v03 split audit, predictions, and joined outcomes at `outputs/assay_ranker_v03_20261123/`. Follow the [v04 run notes](../outputs/assay_development_v04_20261123/README.txt) for cache and replay requirements.

## Run in the approved workspace

From the repository root, set the two paths to your authorized copies. Use a new output directory on each run.

```sh
PROVIDER_ZIP=/approved/path/provider_archive.zip
PROVIDER_ENV=/approved/path/provider_environment.yml
shasum -a 256 "$PROVIDER_ZIP" "$PROVIDER_ENV"

export PYTHONPATH=src
python scripts/fetch_independent_sources.py
python -m g2t.provider_review freeze "$PROVIDER_ZIP" "$PROVIDER_ENV" work/provider-replay
python -m g2t.provider_review evaluate "$PROVIDER_ZIP" work/provider-replay
```

Check both input hashes against the table before replay. Compare the aggregate metrics in `work/provider-replay/evaluation.json` with the [archived summary](../outputs/provider_review_20261123/summary.json). Replay outputs include patient-level records and belong in the approved workspace. This reproduces an analysis on previously inspected assays.
