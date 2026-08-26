# Wave63 environment snapshot

This snapshot documents the environment used for the Wave63 malignancy sensitivity, figure reassembly and final audits. Earlier gates used additional Bioconductor and domain-specific packages, which remain named in their scripts and gate reports.

## Python

- Python 3.9.6
- anndata 0.10.9
- NumPy 2.0.2
- pandas 2.3.3
- SciPy 1.13.1
- scikit-learn 1.6.1
- matplotlib 3.9.4
- PyMuPDF 1.26.5
- Pillow 11.3.0
- networkx 3.2.1
- joblib 1.5.3

The Wave63 SCEVAN sensitivity registers a read-only compatibility handler for the newer H5AD `null/0.1.0` IOSpec. The original H5AD is not modified.

## R

- R 4.6.1
- limma 3.68.4
- edgeR 4.10.1
- fgsea 1.38.0
- ggplot2 4.0.3
- data.table 1.18.4
- sva 3.60.0
- survival 3.8.6

Additional historical-gate dependencies include Biobase, BiocParallel, GenomicRanges, SCEVAN, SingleCellExperiment, scDblFinder, oligo, minfi, WGCNA, metafor, coloc, decoupleR, scTenifoldNet/scTenifoldKnk and platform annotation packages. Replaying an earlier gate requires the versions recorded in its own status/environment output when present.

## Rendering

Set `MPLCONFIGDIR` to a writable temporary directory when the default user cache is not writable. Wave63C figure PDFs are vector-first; PNG is exported at 300 dpi and TIFF at 600 dpi with LZW compression.
