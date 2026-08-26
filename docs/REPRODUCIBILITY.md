# Reproducibility guide

## Exact replay included in the repository

`reproducibility/replay_frozen_external_model.py` loads the serialized PCA5+Ridge object, the frozen 30-gene transform and the expected external predictions. It does not refit or select a model.

```bash
python -m pip install -r environment/requirements-replay.txt
python reproducibility/replay_frozen_external_model.py
```

An exact pass requires probability errors below `1e-12` and identical threshold classifications.

## Full reconstruction

Full reconstruction requires downloading the source data and placing them under the paths expected by the stage scripts. Begin with:

1. `config/data_manifest.tsv` for data roles and source URLs;
2. `reproducibility/analysis_entrypoints.tsv` for analysis and verification commands;
3. the stage-specific lock file under `config/`;
4. the corresponding verification script before interpreting outputs.

The repository preserves negative and nonevaluable analyses. Missing values were not converted to negative results.

## Determinism and scope

- Frozen random seeds and resampling contracts are stored in `config/`.
- The locked external cohort is evaluation-only.
- Cells and spatial areas are not treated as independent patients.
- Compact replay verifies the final model transfer but is not a full raw-data reconstruction.
- Cohort-level external standardization is transductive and does not define an isolated-sample clinical assay.

