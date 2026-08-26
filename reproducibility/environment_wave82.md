# Wave82 final submission environment

Snapshot date: 2026-08-26 (Asia/Shanghai).

## Python

- Python 3.9.6
- NumPy 2.0.2
- pandas 2.3.3
- SciPy 1.13.1
- scikit-learn 1.6.1
- matplotlib 3.9.4
- PyMuPDF 1.26.5
- Pillow 11.3.0

## R

- R 4.6.1
- limma 3.68.4
- edgeR 4.10.1
- fgsea 1.38.0
- ggplot2 4.0.3
- data.table 1.18.4
- survival 3.8.6

## Deterministic replay commands

Run from the repository root:

```bash
python3 reproducibility/replay_frozen_external_model.py
python3 scripts/wave82/01_build_presubmission_readability_figures.py
python3 scripts/wave82/02_run_final_numeric_consistency_audit.py
```

The first command loads the serialized PCA5+Ridge NPZ object, reconstructs all 47 frozen external probabilities and requires absolute probability error below `1e-12` plus exact threshold-classification identity. The second is display-only and reuses the locked published plot grammars. The third verifies 37 numeric, reference, cross-reference, boundary and figure-readability contracts against frozen tables.

Earlier stages used additional packages named in their scripts and stage-specific reports. Raw CEL/IDAT/H5AD objects are intentionally not bundled in the public-release candidate; source accessions and reconstruction entry points are registered separately.
