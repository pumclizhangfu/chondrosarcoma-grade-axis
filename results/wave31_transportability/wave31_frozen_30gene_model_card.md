# Frozen 30-gene grade-ranking model card

## Status

Research-only retrospective model. This document does not authorize clinical use.

## Intended use

- Study-level evaluation of a grade-associated transcriptomic ranking signal in conventional central chondrosarcoma research cohorts.
- Biological localization and transportability sensitivity analyses under fully documented preprocessing.

## Prohibited use

- Diagnosis, screening, treatment selection, surgical planning, pathology replacement or patient-level clinical decision support.
- Application to dedifferentiated, mesenchymal, peripheral or other chondrosarcoma histologies without separate validation.
- Claiming a calibrated isolated-sample probability from the within-sample rank score.

## Population and evidence

- Development: 56 G2/G3 tumors in E-MTAB-7264.
- External evaluation: 47 conventional-central G2/G3 tumors in GSE299759 (G2=29, G3=18).
- No prospective cohort, clinical-utility study or adequately powered subgroup audit.

## Inputs and preprocessing

The frozen PCA5+Ridge model uses 30 genes, five development-derived principal components, ridge C=0.01 and fixed development-derived Platt calibration. Its external RNA-seq implementation maps Ensembl identifiers to HGNC, sums duplicate symbols, uses log2(CPM+1), then standardizes every model gene across the complete 47-sample external batch. The reported probability is therefore label-blind but **transductive** and cannot be reproduced for one future specimen without a fixed external reference distribution and assay calibration.

The sensitivity score ranks all measured genes within one specimen and combines the same frozen 30 coefficients as `sum(weight × centered fractional rank) / sum(abs(weight))`. It is non-transductive but is a ranking score, not a probability, and has no operating threshold.

## External performance

- Transductive probability AUROC 0.6954 (95% bootstrap CI 0.5268–0.8448).
- Within-sample rank score AUROC 0.6839 (95% bootstrap CI 0.5192–0.8295).
- Paired AUROC difference is reported in `wave31_paired_metric_differences.tsv`; it is not a non-inferiority test.
- The development-derived frozen probability threshold had low external sensitivity; the rank score has no frozen threshold and must not inherit that threshold.

## Transportability limits

- Microarray-to-RNA-seq platform shift is only partly addressed.
- The within-sample rank sensitivity was constructed after the signature and external cohort had been inspected; it is not a second external-validation event.
- Similar AUROC does not imply identical patient ranking. Patient-level rank shifts are reported completely in `wave31_paired_external_scores.tsv`.
- Transportability across centers, age, sex, anatomical site, treatment status and technical laboratories is not established.

## Pathology and clinical boundary

Histological grade remains a specialist pathology determination integrated with imaging and anatomy. This expression model is an exploratory research correlate, not an independent or replacement test.

## Reproducibility

- Frozen probability source SHA-256: `7f47704bbf6316e0cad54071cdde4f20e26ee9e197ed95e34a90bd9f2dc98386`.
- Frozen rank-score source SHA-256: `cb77827d7ef8f0ebabf6e39571ee28923898a64f0ccb05660338e1046ae5b2f3`.
- Paired bootstrap: 10,000 grade-stratified patient resamples; seed 310020.
- Analysis lock: `config/wave31_transportability_lock.tsv`.
