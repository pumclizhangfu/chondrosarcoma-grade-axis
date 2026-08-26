## Gate 8 rank-1 candidate patient sensitivity: FOXM1 only, frozen 1000-gene design.
suppressPackageStartupMessages({
  library(Matrix)
  library(scTenifoldKnk)
  library(scTenifoldNet)
  library(RSpectra)
  library(RhpcBLASctl)
  library(jsonlite)
})

root <- normalizePath(getwd())
matrix_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_counts_2000xall_primary.mtx")
genes2000_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_genes_2000.tsv")
genes1000_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_genes_1000.tsv")
cells_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_cells.tsv")
pooled_path <- file.path(root, "results/gate8/virtualko_primary/FOXM1_virtualko_differential_regulation.tsv")
primary_enrichment_path <- file.path(root, "results/gate8/virtualko_primary/gate8_primary_virtualko_core_enrichment.tsv")
out_dir <- file.path(root, "results/gate8/virtualko_patient_sensitivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

core_genes <- c(
  "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
  "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"
)
top_sizes <- c(100L, 200L, 500L)
seeds <- 20260910:20260915
detected_cores <- parallel::detectCores()
n_cores <- if (is.na(detected_cores)) 4L else max(1L, min(4L, detected_cores - 1L))

genes2000 <- read.delim(genes2000_path, stringsAsFactors = FALSE)
genes1000 <- read.delim(genes1000_path, stringsAsFactors = FALSE)
cells <- read.delim(cells_path, stringsAsFactors = FALSE)
counts <- as(readMM(matrix_path), "CsparseMatrix")
rownames(counts) <- genes2000$gene
colnames(counts) <- cells$cell_id
counts <- counts[genes1000$gene, , drop = FALSE]
pooled <- read.delim(pooled_path, stringsAsFactors = FALSE)
primary_enrichment <- read.delim(primary_enrichment_path, stringsAsFactors = FALSE)

robust_manifold_alignment <- function(X, Y, d = 5L, n_cores = 1L) {
  shared_genes <- intersect(rownames(X), rownames(Y))
  X <- X[shared_genes, shared_genes, drop = FALSE]
  Y <- Y[shared_genes, shared_genes, drop = FALSE]
  L <- diag(length(shared_genes))
  wX <- X + 1
  wY <- Y + 1
  wXY <- 0.9 * (sum(wX) + sum(wY)) / (2 * sum(L)) * L
  W <- rbind(cbind(wX, wXY), cbind(t(wXY), wY))
  W <- -W
  diag(W) <- 0
  diag(W) <- -apply(W, 2, sum)
  RhpcBLASctl::omp_set_num_threads(n_cores)
  RhpcBLASctl::blas_set_num_threads(n_cores)
  E <- suppressWarnings(RSpectra::eigs(W, k = max(20L, 4L * d), which = "SR"))
  values <- as.numeric(E$values)
  vectors <- as.matrix(E$vectors)
  ordering <- order(values)
  values <- values[ordering]
  vectors <- vectors[, ordering, drop = FALSE]
  keep <- which(values > 1e-8)
  if (length(keep) < d) stop("Fewer than five positive eigenvectors converged")
  aligned <- vectors[, keep[seq_len(d)], drop = FALSE]
  colnames(aligned) <- paste0("NLMA ", seq_len(d))
  rownames(aligned) <- c(paste0("X_", shared_genes), paste0("Y_", shared_genes))
  aligned
}

align_with_guard <- function(WT, KO) {
  standard <- try(scTenifoldNet::manifoldAlignment(WT, KO, d = 5L, nCores = n_cores), silent = TRUE)
  ok <- !inherits(standard, "try-error") && is.matrix(standard) &&
    ncol(standard) == 5L && all(is.finite(standard))
  if (ok) list(x = standard, method = "package_standard") else
    list(x = robust_manifold_alignment(WT, KO, d = 5L, n_cores = n_cores), method = "frozen_ARPACK_guard")
}

run_patient <- function(patient_id, seed) {
  patient_counts <- counts[, cells$patient_id == patient_id, drop = FALSE]
  if (ncol(patient_counts) < 25L) stop("Too few cells for ", patient_id)
  set.seed(seed)
  wt_list <- scTenifoldNet::makeNetworks(
    X = as.matrix(patient_counts), q = 0.9, nNet = 5L,
    nCells = min(300L, ncol(patient_counts)), scaleScores = TRUE,
    symmetric = FALSE, nComp = 3L, nCores = n_cores
  )
  tensor <- scTenifoldNet::tensorDecomposition(
    xList = wt_list, K = 3L, maxError = 1e-5, maxIter = 1000L, nDecimal = 3L
  )
  strict_direction <- getFromNamespace("strictDirection", "scTenifoldKnk")
  WT <- as.matrix(strict_direction(tensor$X, lambda = 0))
  diag(WT) <- 0
  WT <- t(WT)
  max_abs <- max(abs(WT), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs == 0) stop("Invalid WT network for ", patient_id)
  rescaled <- max_abs > 1
  if (rescaled) WT <- WT / max_abs
  KO <- WT
  KO["FOXM1", ] <- 0
  alignment <- align_with_guard(WT, KO)
  diff <- getFromNamespace("dRegulation", "scTenifoldKnk")(alignment$x, "FOXM1")
  diff <- diff[order(diff$distance, decreasing = TRUE, diff$gene), , drop = FALSE]
  diff$rank_by_distance <- seq_len(nrow(diff))
  write.table(
    diff, file.path(out_dir, paste0(patient_id, "_FOXM1_virtualko.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  saveRDS(
    list(WT = Matrix(WT), KO = Matrix(KO), manifoldAlignment = alignment$x,
         diffRegulation = diff, patient_id = patient_id, seed = seed,
         alignment_method = alignment$method, max_abs_weight_before_rescale = max_abs,
         global_rescale_applied = rescaled),
    file.path(out_dir, paste0(patient_id, "_FOXM1_virtualko_result.rds")),
    compress = FALSE
  )
  universe <- setdiff(diff$gene, "FOXM1")
  core_u <- intersect(core_genes, universe)
  enrichment <- do.call(rbind, lapply(top_sizes, function(top_n) {
    top_genes <- head(universe, min(top_n, length(universe)))
    overlap <- intersect(core_u, top_genes)
    outside_overlap <- max(0, length(core_u) - length(overlap))
    odds <- (length(overlap) / max(1, top_n - length(overlap))) /
      (outside_overlap / max(1, length(universe) - top_n - outside_overlap))
    data.frame(
      patient_id = patient_id, seed = seed, n_cells = ncol(patient_counts),
      top_n = top_n, universe_n = length(universe), core_n_in_universe = length(core_u),
      overlap_n = length(overlap), overlap_genes = paste(overlap, collapse = ","),
      odds_ratio = odds,
      p_value = phyper(length(overlap) - 1, length(core_u), length(universe) - length(core_u),
                       min(top_n, length(universe)), lower.tail = FALSE),
      alignment_method = alignment$method, max_abs_weight_before_rescale = max_abs,
      global_rescale_applied = rescaled,
      stringsAsFactors = FALSE
    )
  }))
  shared <- intersect(pooled$gene, diff$gene)
  rho <- suppressWarnings(cor(
    pooled$distance[match(shared, pooled$gene)],
    diff$distance[match(shared, diff$gene)],
    method = "spearman"
  ))
  list(enrichment = enrichment, rank_correlation = data.frame(
    patient_id = patient_id, seed = seed, n_cells = ncol(patient_counts),
    shared_gene_n = length(shared), spearman_distance_rho = rho,
    stringsAsFactors = FALSE
  ))
}

patients <- sort(unique(cells$patient_id))
stopifnot(length(patients) == 6L)
results <- vector("list", length(patients))
for (i in seq_along(patients)) {
  message("FOXM1 patient sensitivity: ", patients[i], " (seed ", seeds[i], ")")
  results[[i]] <- run_patient(patients[i], seeds[i])
}
enrichment <- do.call(rbind, lapply(results, `[[`, "enrichment"))
enrichment$fdr_bh <- p.adjust(enrichment$p_value, method = "BH")
write.table(enrichment, file.path(out_dir, "gate8_FOXM1_patient_core_enrichment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
rank_correlation <- do.call(rbind, lapply(results, `[[`, "rank_correlation"))
write.table(rank_correlation, file.path(out_dir, "gate8_FOXM1_patient_rank_consistency.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top200 <- enrichment[enrichment$top_n == 200L, , drop = FALSE]
top200$positive_support <- top200$overlap_n >= 1L & top200$odds_ratio > 1
pooled_fdr_pass <- any(primary_enrichment$candidate == "FOXM1" & primary_enrichment$fdr_bh < 0.05)
supportive_patient_n <- sum(top200$positive_support)
supportive_gate_pass <- pooled_fdr_pass && supportive_patient_n >= 3L
decision <- data.frame(
  candidate = "FOXM1", pooled_any_locked_topN_fdr_lt_0.05 = pooled_fdr_pass,
  patient_top200_positive_support_n = supportive_patient_n,
  required_patient_n = 3L, supportive_gate_pass = supportive_gate_pass,
  stringsAsFactors = FALSE
)
write.table(decision, file.path(out_dir, "gate8_FOXM1_supportive_gate_decision.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write_json(
  list(
    interpretation = "Distance/rank only; no post-KO direction",
    candidate = "FOXM1", patient_order = patients,
    seeds = setNames(as.list(seeds), patients), nCores = n_cores,
    parameters = list(nGenes = 1000L, nNet = 5L, nCells = 300L, nComp = 3L,
                      q = 0.9, tensor_K = 3L, manifold_dimensions = 5L),
    supportive_gate_pass = supportive_gate_pass
  ),
  file.path(out_dir, "gate8_FOXM1_patient_sensitivity_audit.json"),
  pretty = TRUE, auto_unbox = TRUE
)
print(enrichment)
print(rank_correlation)
print(decision)
