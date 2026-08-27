# Chondrosarcoma grade axis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22119540.svg)](https://doi.org/10.5281/zenodo.22119540)

Reproducibility repository for **“Cross-Platform Multi-Omics Maps a Proliferation-Dominant Grade Axis to Cycling Malignant Cells in Conventional Central Chondrosarcoma.”**

The study integrates patient-aware single-cell analysis, a nested benchmark of 113 machine-learning workflows, a locked external RNA evaluation, paired RNA–methylation analysis, cross-platform module preservation, virtual perturbation, spatial profiling, pharmacogenomics and human-genetic boundary analyses.

## What this repository contains

- `scripts/`: analysis, verification and publication-figure code.
- `config/`: frozen cohort roles, model registries, statistical locks and figure contracts.
- `results/`: compact derived tables, audit outputs and the frozen model replay objects.
- `reproducibility/`: stage entry points, environment snapshots and the exact external-model replay.
- `figures/`: final main-figure PDFs and the assembled supplementary-figure PDF.
- `docs/`: data-access, reproducibility and public-release documentation.

Raw CEL, IDAT, H5AD, large expression matrices and controlled-access resources are **not redistributed**. The public source accessions and reconstruction entry points are documented in [`docs/DATA_ACCESS.md`](docs/DATA_ACCESS.md) and [`reproducibility/analysis_entrypoints.tsv`](reproducibility/analysis_entrypoints.tsv).

## Minimum exact replay

The included compact replay bundle reconstructs all 47 locked external probabilities without refitting:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements-replay.txt
python reproducibility/replay_frozen_external_model.py
```

Expected result:

- 47 samples;
- 30 frozen genes;
- maximum probability error below `1e-12`;
- exact classification-vector match.

Run the repository safety and integrity gate with:

```bash
python scripts/repository/verify_public_release.py
```

## Reproducibility levels

1. **Exact compact replay:** the external PCA5+Ridge prediction vector can be reconstructed entirely from included files.
2. **Frozen-output verification:** compact result tables and checksums allow the reported statistics and figure inputs to be audited without redistributing source datasets.
3. **Full reconstruction:** source data must be downloaded from their original repositories and processed through the stage entry points. Some upstream assets are controlled-access or version-specific.

The external transformation uses label-free cohort-level standardization and is therefore transductive. The repository does not represent a deployable isolated-sample diagnostic assay.

## Key entry points

| Stage | Analysis | Verification |
|---|---|---|
| Single-cell atlas | `scripts/gate2_prepare_qc.py` | `scripts/gate2_merge_malignancy.py` |
| Patient-aware cNMF | `scripts/gate3_prepare_cnmf.py` | `scripts/gate3_finalize_program_adjudication.py` |
| 113-workflow benchmark | `scripts/gate5_full_benchmark.py` | `scripts/gate5_benchmark_audit.py` |
| Locked external evaluation | `scripts/gate6_prepare_external_predictions.py` | `scripts/gate6_verify_final_outputs.py` |
| Virtual perturbation | `scripts/gate10/01_fit_celloracle_patient_grn.py` | `scripts/gate10/03_figures_sensitivity_and_audit.py` |
| Spatial analysis | `scripts/gate11/01_run_geomx_spatial.py` | `scripts/gate11/02_verify_gate11_outputs.py` |
| Functional pharmacogenomics | `scripts/gate12/01_run_functional_pharmacogenomics.py` | `scripts/gate12/02_verify_gate12_outputs.py` |
| Real perturbations | `scripts/gate13/01_run_gate13_perturbation.R` | `scripts/gate13/03_verify_gate13.py` |
| Human genetics | `scripts/gate14/01_extract_gate14_instruments.py` | `scripts/gate14/04_verify_gate14.py` |
| Paired RNA–methylation | `scripts/wave64/01_run_chrome_paired_analysis.R` | `scripts/wave64/02_verify_chrome_paired_analysis.py` |

The complete registry is in [`reproducibility/analysis_entrypoints.tsv`](reproducibility/analysis_entrypoints.tsv).

## Citation

For exact reproducibility, cite the archived `v1.0.0` release using the version DOI [10.5281/zenodo.22119541](https://doi.org/10.5281/zenodo.22119541). The concept DOI [10.5281/zenodo.22119540](https://doi.org/10.5281/zenodo.22119540) resolves to the latest archived version. Machine-readable citation metadata are provided in [`CITATION.cff`](CITATION.cff).

## License

This repository is distributed under the [MIT License](LICENSE).
