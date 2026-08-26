#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
archive <- if (length(args) >= 1L) args[[1L]] else "/private/tmp/wave80_msigdb.2026.1.zip"
root <- normalizePath(if (length(args) >= 2L) args[[2L]] else ".", mustWork = TRUE)
expected_md5 <- "512ba99c6827141a9d471972b812d4ac"

if (!file.exists(archive)) stop("MSigDB archive not found: ", archive)
observed_md5 <- unname(tools::md5sum(archive))
if (!identical(observed_md5, expected_md5)) {
  stop("MSigDB archive MD5 mismatch: ", observed_md5)
}

extract_dir <- tempfile("wave80_msigdb_")
dir.create(extract_dir, recursive = TRUE)
on.exit(unlink(extract_dir, recursive = TRUE, force = TRUE), add = TRUE)

rds_names <- c(
  "msigdb.2026.1.Hs.C2.rds",
  "msigdb.2026.1.Hs.C5.rds",
  "msigdb.2026.1.Hs.H.rds"
)
utils::unzip(archive, files = rds_names, exdir = extract_dir)
c2 <- readRDS(file.path(extract_dir, rds_names[[1L]]))
c5 <- readRDS(file.path(extract_dir, rds_names[[2L]]))
h <- readRDS(file.path(extract_dir, rds_names[[3L]]))

targets <- data.frame(
  source_set = c(
    "GOBP_CELL_CYCLE",
    "REACTOME_CELL_CYCLE",
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT",
    "BENPORATH_PROLIFERATION"
  ),
  source_collection = c("C5", "C2", "H", "H", "C2"),
  expected_unique_genes = c(1754L, 688L, 200L, 200L, 147L),
  stringsAsFactors = FALSE
)

tables <- list(C2 = c2, C5 = c5, H = h)
columns <- c(
  "db_gene_symbol", "db_ncbi_gene", "db_ensembl_gene", "gs_id", "gs_name",
  "gs_collection", "gs_subcollection", "gs_collection_name", "gs_description",
  "gs_source_species", "gs_pmid", "gs_exact_source", "gs_url", "db_version",
  "db_target_species"
)

members <- do.call(rbind, lapply(seq_len(nrow(targets)), function(i) {
  target <- targets[i, ]
  source <- tables[[target$source_collection]]
  x <- source[source$gs_name == target$source_set, columns, drop = FALSE]
  x <- x[!duplicated(x$db_gene_symbol), , drop = FALSE]
  if (nrow(x) != target$expected_unique_genes) {
    stop(target$source_set, " recovered ", nrow(x), " rather than ", target$expected_unique_genes)
  }
  x$source_set <- target$source_set
  x$source_collection_file <- target$source_collection
  x
}))
rownames(members) <- NULL
members <- members[, c("source_set", "source_collection_file", columns), drop = FALSE]
names(members)[names(members) == "db_gene_symbol"] <- "gene_symbol"
members <- members[order(members$source_set, members$gene_symbol), ]

collapse_unique <- function(x) paste(sort(unique(x[nzchar(x)])), collapse = ";")
by_gene <- split(members, members$gene_symbol)
union <- do.call(rbind, lapply(by_gene, function(x) {
  data.frame(
    gene_symbol = x$gene_symbol[[1L]],
    source_set_count = length(unique(x$source_set)),
    source_sets = collapse_unique(x$source_set),
    NCBI_Gene_IDs = collapse_unique(x$db_ncbi_gene),
    Ensembl_Gene_IDs = collapse_unique(x$db_ensembl_gene),
    db_version = collapse_unique(x$db_version),
    stringsAsFactors = FALSE
  )
}))
rownames(union) <- NULL
union <- union[order(union$gene_symbol), ]

summary <- do.call(rbind, lapply(split(members, members$source_set), function(x) {
  data.frame(
    source_set = x$source_set[[1L]],
    unique_genes = length(unique(x$gene_symbol)),
    collection = collapse_unique(x$gs_collection),
    subcollection = collapse_unique(x$gs_subcollection),
    exact_source = collapse_unique(x$gs_exact_source),
    PMID = collapse_unique(x$gs_pmid),
    URL = collapse_unique(x$gs_url),
    db_version = collapse_unique(x$db_version),
    stringsAsFactors = FALSE
  )
}))
summary <- summary[match(targets$source_set, summary$source_set), ]
summary$expected_unique_genes <- targets$expected_unique_genes
summary$pass <- summary$unique_genes == summary$expected_unique_genes
summary <- rbind(
  summary,
  data.frame(
    source_set = "EXTENDED_CELL_CYCLE_UNION",
    unique_genes = nrow(union),
    collection = "C2;C5;H",
    subcollection = "CGP;CP:REACTOME;GO:BP;Hallmark",
    exact_source = "union_of_five_frozen_sets",
    PMID = "18443585;26771021",
    URL = "GO:0007049;R-HSA-1640170",
    db_version = "2026.1.Hs",
    expected_unique_genes = nrow(union),
    pass = TRUE,
    stringsAsFactors = FALSE
  )
)

config_dir <- file.path(root, "config")
membership_connection <- gzfile(
  file.path(config_dir, "wave80_extended_cell_cycle_membership.tsv.gz"),
  open = "wt"
)
write.table(members, membership_connection, sep = "\t", quote = FALSE, row.names = FALSE)
close(membership_connection)
write.table(
  union,
  file.path(config_dir, "wave80_extended_cell_cycle_union.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  summary,
  file.path(config_dir, "wave80_extended_cell_cycle_source_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("WAVE80_GENE_SETS_EXTRACTED\n")
cat("MSigDB archive MD5:", observed_md5, "\n")
cat("Extended union genes:", nrow(union), "\n")
print(summary[, c("source_set", "unique_genes", "expected_unique_genes", "pass")], row.names = FALSE)
