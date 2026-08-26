# Data access and redistribution boundary

This repository contains code, frozen configuration, compact derived tables and a 47-sample × 30-gene standardized replay matrix. It does not redistribute raw or large source datasets.

## Primary datasets

| Resource | Role | Access |
|---|---|---|
| GSE184118 | Single-cell state discovery | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184118) |
| E-MTAB-7264/7263/7265/8213 | Model development and targeted multi-omics | [BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-7264) |
| GSE299759 | Locked external RNA evaluation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299759) |
| GSE280135 | Same-patient methylation comparison | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280135) |
| GSE303334 | Contextual ordinal replication | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303334) |
| GSE104782 | Osteoarthritic-cartilage reference mapping | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104782) |
| GeoMx sarcoma manuscript | Targeted spatial context | [GitHub](https://github.com/obsidiantx/sarcoma-manuscript) |

## Supporting resources

Perturbation analyses use GSE156565, GSE248490, GSE289237 and GSE261434. Functional analyses use public DepMap, GDSC and PRISM releases. Human-genetic boundary analyses use public GWAS/QTL summary resources; controlled-access sources are not redistributed.

The complete accession-level manifest, frozen role and critical limitation for each resource are recorded in [`config/data_manifest.tsv`](../config/data_manifest.tsv). Users are responsible for complying with each source repository's terms and citation requirements.

