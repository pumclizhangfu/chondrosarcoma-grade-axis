## Gate 8 primary virtual knockout: frozen pooled scTenifoldKnk analysis.
suppressPackageStartupMessages({
  library(Matrix)
  library(scTenifoldKnk)
  library(scTenifoldNet)
  library(RSpectra)
  library(RhpcBLASctl)
  library(jsonlite)
})

root <- normalizePath(file.path(dirname(commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))]), "../.."), mustWork = FALSE)
root <- sub("^--file=", "", root)
if (!file.exists(file.path(root, "config/gate8_regulatory_virtualko_lock.tsv"))) {
  stop("Run this script from the repository checkout so config/gate8_regulatory_virtualko_lock.tsv is available")
}

matrix_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_counts_2000xall_primary.mtx")
genes_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_genes_2000.tsv")
cells_path <- file.path(root, "data/processed/GSE184118/GSE184118_gate8_virtualko_cells.tsv")
candidates_path <- file.path(root, "results/gate8/gate8_virtualko_candidates.tsv")
out_dir <- file.path(root, "results/gate8/virtualko_primary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

core_genes <- c(
  "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
  "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"
)
candidate_seeds <- c(20260901L, 20260902L, 20260903L)
top_sizes <- c(100L, 200L, 500L)
n_cores <- max(1L, min(8L, parallel::detectCores() - 1L))

genes <- read.delim(genes_path, check.names = FALSE, stringsAsFactors = FALSE)
cells <- read.delim(cells_path, check.names = FALSE, stringsAsFactors = FALSE)
candidates <- read.delim(candidates_path, check.names = FALSE, stringsAsFactors = FALSE)
counts <- as(readMM(matrix_path), "dgCMatrix")
stopifnot(nrow(counts) == nrow(genes), ncol(counts) == nrow(cells))
rownames(counts) <- genes$gene
colnames(counts) <- cells$cell_id
if (!is.logical(cells$pooled_selected)) {
  cells$pooled_selected <- tolower(as.character(cells$pooled_selected)) == "true"
}
stopifnot(sum(cells$pooled_selected) == 5624L)
pooled_counts <- counts[, cells$pooled_selected, drop = FALSE]

robust_manifold_alignment <- function(X, Y, d = 5L, n_cores = 1L) {
  shared_genes <- intersect(rownames(X), rownames(Y))
  X <- X[shared_genes, shared_genes, drop = FALSE]
  Y <- Y[shared_genes, shared_genes, drop = FALSE]
  identity_link <- diag(length(shared_genes))
  wX <- X + 1
  wY <- Y + 1
  wXY <- 0.9 * (sum(wX) + sum(wY)) / (2 * sum(identity_link)) * identity_link
  W <- rbind(cbind(wX, wXY), cbind(t(wXY), wY))
  W <- -W
  diag(W) <- 0
  diag(W) <- -apply(W, 2, sum)
  RhpcBLASctl::omp_set_num_threads(n_cores)
  RhpcBLASctl::blas_set_num_threads(n_cores)
  k <- max(20L, 4L * d)
  E <- suppressWarnings(RSpectra::eigs(W, k = k, which = "SR"))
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

align_with_frozen_guard <- function(WT, KO, d = 5L, n_cores = 1L) {
  standard <- try(
    scTenifoldNet::manifoldAlignment(WT, KO, d = d, nCores = n_cores),
    silent = TRUE
  )
  standard_ok <- !inherits(standard, "try-error") &&
    is.matrix(standard) && ncol(standard) == d && all(is.finite(standard))
  if (standard_ok) {
    list(alignment = standard, method = "package_standard")
  } else {
    list(
      alignment = robust_manifold_alignment(WT, KO, d = d, n_cores = n_cores),
      method = "frozen_ARPACK_guard"
    )
  }
}

run_candidate <- function(tf, seed) {
  if (!tf %in% rownames(pooled_counts)) stop(tf, " is absent from the frozen matrix")
  set.seed(seed)
  wt_list <- scTenifoldNet::makeNetworks(
    X = as.matrix(pooled_counts), q = 0.9, nNet = 10L,
    nCells = min(500L, ncol(pooled_counts)), scaleScores = TRUE,
    symmetric = FALSE, nComp = 3L, nCores = n_cores
  )
  tensor <- scTenifoldNet::tensorDecomposition(
    xList = wt_list, K = 3L, maxError = 1e-5, maxIter = 1000L, nDecimal = 3L
  )
  strict_direction <- getFromNamespace("strictDirection", "scTenifoldKnk")
  WT <- as.matrix(strict_direction(tensor$X, lambda = 0))
  diag(WT) <- 0
  WT <- t(WT)
  max_abs_before_rescale <- max(abs(WT), na.rm = TRUE)
  if (!is.finite(max_abs_before_rescale) || max_abs_before_rescale == 0) {
    stop("Invalid reconstructed WT network for ", tf)
  }
  rescaled <- max_abs_before_rescale > 1
  if (rescaled) WT <- WT / max_abs_before_rescale
  KO <- WT
  KO[tf, ] <- 0
  alignment <- align_with_frozen_guard(WT, KO, d = 5L, n_cores = n_cores)
  diff_function <- getFromNamespace("dRegulation", "scTenifoldKnk")
  diff <- diff_function(alignment$alignment, tf)
  diff <- diff[order(diff$distance, decreasing = TRUE, diff$gene), , drop = FALSE]
  diff$rank_by_distance <- seq_len(nrow(diff))
  write.table(
    diff,
    file.path(out_dir, paste0(tf, "_virtualko_differential_regulation.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  saveRDS(
    list(
      WT = Matrix(WT), KO = Matrix(KO), manifoldAlignment = alignment$alignment,
      diffRegulation = diff, candidate = tf, seed = seed,
      alignment_method = alignment$method,
      max_abs_weight_before_rescale = max_abs_before_rescale,
      global_rescale_applied = rescaled
    ),
    file.path(out_dir, paste0(tf, "_virtualko_result.rds")),
    compress = FALSE
  )
  universe <- setdiff(diff$gene, tf)
  core_u <- intersect(core_genes, universe)
  enrichment <- do.call(rbind, lapply(top_sizes, function(top_n) {
    top_genes <- head(setdiff(diff$gene, tf), min(top_n, length(universe)))
    overlap <- intersect(core_u, top_genes)
    data.frame(
      candidate = tf,
      top_n = top_n,
      universe_n = length(universe),
      core_n_in_universe = length(core_u),
      overlap_n = length(overlap),
      overlap_genes = paste(overlap, collapse = ","),
      odds_ratio = if (length(core_u) == 0) NA_real_ else
        (length(overlap) / max(1, top_n - length(overlap))) /
        (max(0, length(core_u) - length(overlap)) / max(1, length(universe) - top_n - length(core_u) + length(overlap))),
      p_value = phyper(
        q = length(overlap) - 1,
        m = length(core_u),
        n = length(universe) - length(core_u),
        k = min(top_n, length(universe)),
        lower.tail = FALSE
      ),
      stringsAsFactors = FALSE
    )
  }))
  list(
    enrichment = enrichment,
    provenance = data.frame(
      candidate = tf, seed = seed, n_genes = nrow(pooled_counts),
      n_cells = ncol(pooled_counts), n_cores = n_cores,
      alignment_method = alignment$method,
      max_abs_weight_before_rescale = max_abs_before_rescale,
      global_rescale_applied = rescaled,
      stringsAsFactors = FALSE
    )
  )
}

candidate_names <- candidates$TF[order(candidates$candidate_final_rank)]
if (length(candidate_names) == 0) stop("No candidates passed the frozen GRN gate")
results <- vector("list", length(candidate_names))
for (i in seq_along(candidate_names)) {
  message("Running primary virtual KO: ", candidate_names[i], " (seed ", candidate_seeds[i], ")")
  results[[i]] <- run_candidate(candidate_names[i], candidate_seeds[i])
}
enrichment <- do.call(rbind, lapply(results, `[[`, "enrichment"))
enrichment$fdr_bh <- p.adjust(enrichment$p_value, method = "BH")
write.table(
  enrichment, file.path(out_dir, "gate8_primary_virtualko_core_enrichment.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
provenance <- do.call(rbind, lapply(results, `[[`, "provenance"))
write.table(
  provenance, file.path(out_dir, "gate8_primary_virtualko_provenance.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write_json(
  list(
    interpretation = "Differential-regulation distance/rank only; no post-KO direction or fold change",
    scTenifoldKnk_version = as.character(packageVersion("scTenifoldKnk")),
    scTenifoldNet_version = as.character(packageVersion("scTenifoldNet")),
    Matrix_version = as.character(packageVersion("Matrix")),
    candidate_seeds = setNames(as.list(candidate_seeds[seq_along(candidate_names)]), candidate_names),
    parameters = list(
      nNet = 10L, nCells = min(500L, ncol(pooled_counts)), nComp = 3L,
      q = 0.9, scaleScores = TRUE, symmetric = FALSE,
      tensor_K = 3L, tensor_maxIter = 1000L, tensor_maxError = 1e-5,
      manifold_dimensions = 5L
    )
  ),
  file.path(out_dir, "gate8_primary_virtualko_audit.json"),
  pretty = TRUE, auto_unbox = TRUE
)
print(enrichment)
message("Primary Gate 8 virtual KO complete")
