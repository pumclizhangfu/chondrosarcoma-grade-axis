# Final numeric and cross-reference consistency report

- Status: **PASS**
- Checks: 37/37 passed
- References: 55; citation contexts: 71
- Figure inventory: 6 main and 24 supplementary figures

| Check | Category | Status | Observed | Expected |
|---|---|---:|---|---|
| R01 | references | PASS | 55 | sequential 1-55 |
| R02 | references | PASS | 55 | 55 |
| R03 | references | PASS | 71 | 71 |
| X01 | cross_reference | PASS | [1, 2, 3, 4, 5, 6] | 1-6 |
| X02 | cross_reference | PASS | S1-S24 | S1-S24 |
| X03 | cross_reference | PASS | S1-S18 | S1-S18 |
| X04 | legend_inventory | PASS | ['1', '2', '3', '4', '5', '6'] | Figures 1-6 |
| X05 | legend_inventory | PASS | 24 | 24 |
| X06 | legend_inventory | PASS | legacy range absent | legacy S1-S23 absent |
| N01 | internal_model | PASS | 0.7783 | 0.7783 |
| N02 | internal_model | PASS | 0.7557 | 0.7557 |
| N03 | internal_model | PASS | 0.0226 (-0.0362, 0.0875) | 0.0226; interval crosses zero |
| N04 | internal_model | PASS | False | False |
| N05 | permutation | PASS | 0/200; P=0.005 | 0/200; P=0.005 |
| N06 | external_model | PASS | 0.6954 | 0.6954 |
| N07 | external_model | PASS | 0.2778 | 0.2778 |
| N08 | external_model | PASS | 0.8966 | 0.8966 |
| N09 | external_model | PASS | [[26, 3], [13, 5]] | [[26,3],[13,5]] |
| B01 | claim_boundary | PASS | present | external analysis labelled transductive and cohort-level |
| B02 | claim_boundary | PASS | present | frozen sensitivity visible in abstract and Figure 3 legend |
| N10 | single_cell | PASS | 2 | 2 |
| B03 | claim_boundary | PASS | present | P7 occurrence and non-universal boundary explicit |
| B04 | claim_boundary | PASS | present | formal grade contrast n=5 and patient-level inference |
| N11 | single_cell | PASS | 12 | 12 |
| N12 | decomposition | PASS | 87.4/96.1 | 87.4/96.1 |
| N13 | cross_omic | PASS | rho=0.325; P=0.033 | rho=0.325; P=0.033 |
| B05 | claim_boundary | PASS | present | CHROME same-patient/no-new-patient boundary |
| N14 | survival | PASS | P7 low=0.44; grade high=3.03 | 0.44; 3.03 |
| N15 | module_preservation | PASS | 6.821-10.288 | 6.821-10.288 |
| N16 | specificity | PASS | 2196 | 2196 |
| N17 | specificity | PASS | 23 | 23 |
| N18 | specificity | PASS | n=242; BH=0.016 | n=242; BH=0.016 |
| F01 | figure_readability | PASS | 12 families/113 workflows | 12/113 |
| F02 | figure_readability | PASS | 113 rows retained | complete details retained in S5/Table S4 |
| F03 | figure_readability | PASS | 4.81492805480957 | >=4.8 pt |
| H01 | submission_hygiene | PASS | {'provisional': 0, 'Targeted spatial audit': 0, 'No demonstrated gain over PCA5+Ridge': 0, 'Selected 113-workflow process:': 0} | all zero |
| H02 | submission_hygiene | PASS | present | Core12 labelled post-external |
