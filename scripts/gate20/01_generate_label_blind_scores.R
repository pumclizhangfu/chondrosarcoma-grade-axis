#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(digest); library(jsonlite)})
options(stringsAsFactors = FALSE, scipen = 999)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "gate20")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

dev_expr_file <- file.path(root, "results", "gate4", "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz")
ext_expr_file <- file.path(root, "results", "gate17", "gate17_external_full_gene_log2cpm.tsv.gz")
model_file <- file.path(root, "results", "gate5_final_model_freeze", "gate5_frozen_pca5_ridge_gene_parameters.tsv")
gmt_file <- file.path(root, "config", "msigdb_hallmark_v2026.1.Hs.symbols.gmt")
lock_file <- file.path(root, "config", "gate20_external_review_lock.tsv")
inputs <- c(dev_expr_file, ext_expr_file, model_file, gmt_file, lock_file)
stopifnot(all(file.exists(inputs)))

read_matrix <- function(path) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  stopifnot(!anyDuplicated(x[[1]]))
  rownames(x) <- x[[1]]
  m <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  stopifnot(!anyNA(m), all(is.finite(m)))
  m
}

dev <- read_matrix(dev_expr_file)
ext <- read_matrix(ext_expr_file)
stopifnot(ncol(dev) == 56L, ncol(ext) == 47L)

core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
model <- read.delim(model_file, check.names = FALSE)
stopifnot(nrow(model) == 30L, !anyDuplicated(model$gene_symbol))
model30 <- model$gene_symbol
weights <- setNames(model$standardized_logit_coefficient, model$gene_symbol)
stopifnot(all(is.finite(weights)), sum(abs(weights)) > 0,
          all(model30 %in% rownames(dev)), all(model30 %in% rownames(ext)))

gmt_lines <- strsplit(readLines(gmt_file, warn = FALSE), "\t", fixed = TRUE)
gmt <- setNames(lapply(gmt_lines, function(x) x[-c(1, 2)]),
                vapply(gmt_lines, `[`, character(1), 1))
e2f <- unique(gmt[["HALLMARK_E2F_TARGETS"]])
g2m <- unique(gmt[["HALLMARK_G2M_CHECKPOINT"]])
stopifnot(length(e2f) == 200L, length(g2m) == 200L)

gene_z_mean <- function(expr, genes) {
  present <- intersect(genes, rownames(expr))
  m <- expr[present, , drop = FALSE]
  variable <- apply(m, 1, sd) > 0
  m <- m[variable, , drop = FALSE]
  stopifnot(nrow(m) > 0L)
  z <- t(scale(t(m)))
  list(score = colMeans(z), genes = rownames(z), requested = length(genes))
}

single_sample_rank_score <- function(expr, frozen_weights) {
  genes <- names(frozen_weights)
  idx <- match(genes, rownames(expr))
  stopifnot(!anyNA(idx))
  denom <- sum(abs(frozen_weights))
  ans <- vapply(seq_len(ncol(expr)), function(j) {
    r <- rank(expr[, j], ties.method = "average")
    centered_fractional_rank <- (r - 0.5) / length(r) - 0.5
    sum(frozen_weights * centered_fractional_rank[idx]) / denom
  }, numeric(1))
  setNames(ans, colnames(expr))
}

build_cohort <- function(expr, cohort) {
  core <- gene_z_mean(expr, core12)
  specifications <- list(
    original = character(),
    leave_core12_out = core12,
    leave_model30_out = model30
  )
  tab <- data.frame(sample_id = colnames(expr), cohort = cohort,
                    core12_score = unname(core$score), check.names = FALSE)
  audit <- list()
  k <- 1L
  for (spec in names(specifications)) {
    exclusion <- specifications[[spec]]
    e2f_genes <- setdiff(e2f, exclusion)
    g2m_genes <- setdiff(g2m, exclusion)
    a <- gene_z_mean(expr, e2f_genes)
    b <- gene_z_mean(expr, g2m_genes)
    e2f_z <- as.numeric(scale(a$score))
    g2m_z <- as.numeric(scale(b$score))
    composite <- (e2f_z + g2m_z) / 2
    residual <- residuals(lm(core$score ~ composite))
    tab[[paste0(spec, "_cell_cycle")]] <- composite
    tab[[paste0(spec, "_residual_core12")]] <- as.numeric(residual)
    for (set_name in c("E2F", "G2M")) {
      original_set <- if (set_name == "E2F") e2f else g2m
      scored <- if (set_name == "E2F") a else b
      audit[[k]] <- data.frame(
        cohort = cohort, specification = spec, gene_set = set_name,
        original_requested = length(original_set),
        excluded_genes_present_in_set = paste(intersect(exclusion, original_set), collapse = ";"),
        excluded_count = length(intersect(exclusion, original_set)),
        post_exclusion_requested = scored$requested,
        covered_variable = length(scored$genes),
        forbidden_overlap_remaining = length(intersect(scored$genes, exclusion))
      )
      k <- k + 1L
    }
  }
  tab$single_sample_rank_score <- unname(single_sample_rank_score(expr, weights))
  list(scores = tab, audit = do.call(rbind, audit))
}

d <- build_cohort(dev, "E-MTAB-7264")
e <- build_cohort(ext, "GSE299759")
scores <- rbind(d$scores, e$scores)
stopifnot(nrow(scores) == 103L,
          !any(c("grade", "outcome", "center") %in% names(scores)))

score_file <- file.path(res_dir, "gate20_label_blind_sample_scores.tsv")
write.table(scores, score_file, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rbind(d$audit, e$audit),
            file.path(res_dir, "gate20_overlap_gene_set_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_symbol = names(weights), standardized_logit_weight = as.numeric(weights),
                       normalized_absolute_weight = abs(weights) / sum(abs(weights)),
                       direction = ifelse(weights > 0, "G3_positive", "G3_negative")),
            file.path(res_dir, "gate20_frozen_rank_score_weights.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

fingerprints <- data.frame(
  file = inputs,
  bytes = file.info(inputs)$size,
  sha256 = vapply(inputs, digest, character(1), algo = "sha256", file = TRUE)
)
write.table(fingerprints, file.path(res_dir, "gate20_label_blind_input_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

integrity <- list(
  stage = "LABEL_BLIND_COMPLETE_BEFORE_GRADE_MERGE",
  samples = nrow(scores), development_samples = nrow(d$scores), external_samples = nrow(e$scores),
  score_columns = names(scores), grade_columns_present = FALSE,
  score_file_sha256 = digest(score_file, algo = "sha256", file = TRUE),
  external_rank_score_sha256 = digest(as.numeric(e$scores$single_sample_rank_score), algo = "sha256"),
  model_weight_source_sha256 = digest(model_file, algo = "sha256", file = TRUE),
  lock_sha256 = digest(lock_file, algo = "sha256", file = TRUE)
)
write_json(integrity, file.path(res_dir, "gate20_label_blind_integrity.json"),
           pretty = TRUE, auto_unbox = TRUE)
writeLines("LABEL_BLIND_COMPLETE_BEFORE_GRADE_MERGE",
           file.path(res_dir, "gate20_label_blind_status.txt"))
cat("LABEL_BLIND_COMPLETE_BEFORE_GRADE_MERGE", nrow(scores), "samples\n")
