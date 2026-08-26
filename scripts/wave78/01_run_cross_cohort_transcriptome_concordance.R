#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
  library(digest)
  library(jsonlite)
})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(780026)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results", "wave78_cross_cohort_transcriptome_concordance")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

paths <- list(
  lock = file.path(root, "config/wave78_cross_cohort_transcriptome_concordance_lock.tsv"),
  prototypes = file.path(root, "config/wave78_published_figure_prototypes.tsv"),
  development_matrix = file.path(root, "results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"),
  development_metadata = file.path(root, "results/gate4/emtab7264_G2_G3_development_sample_map.tsv"),
  external_matrix = file.path(root, "results/gate17/gate17_external_full_gene_log2cpm.tsv.gz"),
  external_metadata = file.path(root, "results/gate6/gate6_external_evaluated_predictions.tsv"),
  hallmarks = file.path(root, "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt"),
  model = file.path(root, "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv")
)
stopifnot(all(file.exists(unlist(paths))))

fingerprints <- data.frame(
  input = names(paths),
  path = vapply(paths, function(x) sub(paste0("^", root, "/"), "", x), character(1)),
  bytes = vapply(paths, function(x) file.info(x)$size, numeric(1)),
  sha256 = vapply(paths, function(x) digest(x, file = TRUE, algo = "sha256"), character(1))
)
write.table(fingerprints, file.path(res_dir, "wave78_input_fingerprints.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

read_expr <- function(path) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  genes <- as.character(x[[1]])
  stopifnot(!anyDuplicated(genes), all(nzchar(genes)))
  m <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  rownames(m) <- genes
  m
}

read_gmt <- function(path) {
  z <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  sets <- lapply(z, function(x) unique(x[-c(1, 2)]))
  names(sets) <- vapply(z, `[`, character(1), 1)
  sets
}

dev_all <- read_expr(paths$development_matrix)
ext_all <- read_expr(paths$external_matrix)
dev_meta <- read.delim(paths$development_metadata, check.names = FALSE)
ext_meta <- read.delim(paths$external_metadata, check.names = FALSE)
hallmarks <- read_gmt(paths$hallmarks)
stopifnot(length(hallmarks) == 50L,
          all(c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT") %in% names(hallmarks)))

dev_samples <- dev_meta$sample_id
ext_samples <- ext_meta$sample_id
stopifnot(nrow(dev_meta) == 56L, nrow(ext_meta) == 47L,
          all(dev_samples %in% colnames(dev_all)), all(ext_samples %in% colnames(ext_all)),
          identical(sort(unique(dev_meta$grade_binary)), c("G2", "G3")),
          identical(sort(unique(ext_meta$grade_canonical)), c("G2", "G3")))
dev_all <- dev_all[, dev_samples, drop = FALSE]
ext_all <- ext_all[, ext_samples, drop = FALSE]

common <- intersect(rownames(dev_all), rownames(ext_all))
dev_sd_common <- apply(dev_all[common, , drop = FALSE], 1, sd)
ext_sd_common <- apply(ext_all[common, , drop = FALSE], 1, sd)
ext_detection <- rowMeans(ext_all[common, , drop = FALSE] > 1)
keep <- is.finite(dev_sd_common) & dev_sd_common > 0 &
  is.finite(ext_sd_common) & ext_sd_common > 0 & ext_detection >= 0.20
genes <- sort(common[keep])
stopifnot(length(common) == 23583L, length(genes) == 14530L)
dev <- dev_all[genes, , drop = FALSE]
ext <- ext_all[genes, , drop = FALSE]

core12_requested <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
                      "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")
core12 <- intersect(core12_requested, genes)
cycle_union <- intersect(genes, union(hallmarks$HALLMARK_E2F_TARGETS,
                                      hallmarks$HALLMARK_G2M_CHECKPOINT))
noncycle <- setdiff(genes, cycle_union)
stopifnot(length(core12) == 11L, identical(setdiff(core12_requested, core12), "NUSAP1"),
          length(cycle_union) > 250L, length(noncycle) > 14000L)

universe <- data.frame(
  gene_symbol = genes,
  external_detection_fraction_log2cpm_gt_1 = ext_detection[genes],
  development_sd = dev_sd_common[genes],
  external_sd = ext_sd_common[genes],
  hallmark_E2F_or_G2M = genes %in% cycle_union,
  Core12 = genes %in% core12_requested
)
write.table(universe, gzfile(file.path(res_dir, "wave78_frozen_gene_universe.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

fit_effects <- function(expr, grade, center = NULL) {
  grade <- factor(grade, levels = c("G2", "G3"))
  design <- if (is.null(center)) {
    model.matrix(~ grade)
  } else {
    model.matrix(~ factor(center) + grade)
  }
  coef_name <- "gradeG3"
  stopifnot(coef_name %in% colnames(design), qr(design)$rank == ncol(design))
  fit <- eBayes(lmFit(expr, design), trend = TRUE, robust = TRUE)
  s <- sqrt(rowSums((expr - rowMeans(expr))^2) / (ncol(expr) - 1))
  zexpr <- sweep(sweep(expr, 1, rowMeans(expr), "-"), 1, s, "/")
  zfit <- lmFit(zexpr, design)
  p <- fit$p.value[, coef_name]
  beta <- fit$coefficients[, coef_name]
  std_beta <- zfit$coefficients[, coef_name]
  rank_metric <- sign(beta) * -log10(pmax(p, .Machine$double.xmin))
  data.frame(
    gene_symbol = rownames(expr), coefficient_G3_minus_G2 = beta,
    standardized_grade_beta = std_beta,
    moderated_t = fit$t[, coef_name], p_value = p,
    BH = p.adjust(p, method = "BH"), rank_metric = rank_metric,
    residual_df = fit$df.residual, prior_df = fit$df.prior,
    stringsAsFactors = FALSE
  )
}

dev_eff <- fit_effects(dev, dev_meta$grade_binary, dev_meta$center)
ext_eff <- fit_effects(ext, ext_meta$grade_canonical)
dev_eff$cohort <- "E-MTAB-7264"
ext_eff$cohort <- "GSE299759"

add_deterministic_ranks <- function(x) {
  up_order <- order(-x$rank_metric, -abs(x$standardized_grade_beta), x$gene_symbol)
  down_order <- order(x$rank_metric, -abs(x$standardized_grade_beta), x$gene_symbol)
  x$rank_up <- match(seq_len(nrow(x)), up_order)
  x$rank_down <- match(seq_len(nrow(x)), down_order)
  x
}
dev_eff <- add_deterministic_ranks(dev_eff)
ext_eff <- add_deterministic_ranks(ext_eff)
effects <- rbind(dev_eff, ext_eff)
effects <- effects[, c("cohort", setdiff(names(effects), "cohort"))]
write.table(effects, gzfile(file.path(res_dir, "wave78_cohort_gene_effects.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

effect_by_gene <- function(x, column) setNames(x[[column]], x$gene_symbol)
dev_std <- effect_by_gene(dev_eff, "standardized_grade_beta")
ext_std <- effect_by_gene(ext_eff, "standardized_grade_beta")

strata <- list(
  all_genes = genes,
  E2F_G2M_union = cycle_union,
  non_E2F_G2M = noncycle,
  Core12 = core12
)

metric_once <- function(ext_beta, label) {
  do.call(rbind, lapply(names(strata), function(s) {
    g <- strata[[s]]
    ok <- is.finite(dev_std[g]) & is.finite(ext_beta[g])
    data.frame(iteration = label, stratum = s, n_genes = sum(ok),
               spearman_rho = cor(dev_std[g][ok], ext_beta[g][ok], method = "spearman"),
               same_direction_n = sum(sign(dev_std[g][ok]) == sign(ext_beta[g][ok])),
               same_direction_fraction = mean(sign(dev_std[g][ok]) == sign(ext_beta[g][ok])))
  }))
}
observed_concordance <- metric_once(ext_std, 0L)

# External-patient bootstrap for cross-cohort effect concordance. Expression SD is
# frozen from the original external cohort, so each bootstrap estimates uncertainty
# in the transported standardized mean difference without changing the gene scale.
B_boot <- 2000L
g2_idx <- which(ext_meta$grade_canonical == "G2")
g3_idx <- which(ext_meta$grade_canonical == "G3")
ext_sd <- apply(ext, 1, sd)
boot_rows <- vector("list", B_boot)
for (b in seq_len(B_boot)) {
  i2 <- sample(g2_idx, length(g2_idx), replace = TRUE)
  i3 <- sample(g3_idx, length(g3_idx), replace = TRUE)
  beta_b <- (rowMeans(ext[, i3, drop = FALSE]) - rowMeans(ext[, i2, drop = FALSE])) / ext_sd
  names(beta_b) <- genes
  boot_rows[[b]] <- metric_once(beta_b, b)
}
bootstrap <- do.call(rbind, boot_rows)
write.table(bootstrap, gzfile(file.path(res_dir, "wave78_external_patient_bootstrap.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

boot_summary <- do.call(rbind, lapply(names(strata), function(s) {
  z <- bootstrap[bootstrap$stratum == s, ]
  data.frame(stratum = s,
             rho_ci_low = unname(quantile(z$spearman_rho, 0.025, na.rm = TRUE)),
             rho_ci_high = unname(quantile(z$spearman_rho, 0.975, na.rm = TRUE)),
             same_direction_ci_low = unname(quantile(z$same_direction_fraction, 0.025, na.rm = TRUE)),
             same_direction_ci_high = unname(quantile(z$same_direction_fraction, 0.975, na.rm = TRUE)))
}))

order_genes <- function(eff, universe_genes, direction = c("up", "down")) {
  direction <- match.arg(direction)
  x <- eff[match(universe_genes, eff$gene_symbol), ]
  stopifnot(!anyNA(x$gene_symbol))
  o <- if (direction == "up") {
    order(-x$rank_metric, -abs(x$standardized_grade_beta), x$gene_symbol)
  } else {
    order(x$rank_metric, -abs(x$standardized_grade_beta), x$gene_symbol)
  }
  x$gene_symbol[o]
}

cum2d <- function(m) {
  z <- apply(m, 2, cumsum)
  t(apply(z, 1, cumsum))
}

log_bh <- function(logp) {
  n <- length(logp)
  finite_logp <- pmax(logp, -1e6)
  o <- order(finite_logp)
  q <- finite_logp[o] + log(n / seq_len(n))
  q <- rev(cummin(rev(q)))
  q <- pmin(q, 0)
  out <- numeric(n)
  out[o] <- q
  out
}

rrho_quadrant <- function(order_dev, order_ext, quadrant, universe_label, step) {
  N <- length(order_dev)
  stopifnot(length(order_ext) == N, setequal(order_dev, order_ext))
  thresholds <- unique(c(seq(step, N, by = step), N))
  L <- length(thresholds)
  rank_dev <- setNames(seq_len(N), order_dev)
  rank_ext <- setNames(seq_len(N), order_ext)
  shared_order <- names(rank_dev)
  b1 <- pmin(L, ceiling(rank_dev[shared_order] / step))
  b2 <- pmin(L, ceiling(rank_ext[shared_order] / step))
  cell <- matrix(tabulate(b1 + (b2 - 1L) * L, nbins = L * L), nrow = L, ncol = L)
  overlap <- cum2d(cell)
  n_dev <- outer(thresholds, rep(1, L))
  n_ext <- outer(rep(1, L), thresholds)
  logp <- phyper(overlap - 1, m = n_dev, n = N - n_dev, k = n_ext,
                 lower.tail = FALSE, log.p = TRUE)
  a <- overlap
  b <- n_dev - a
  c <- n_ext - a
  d <- N - a - b - c
  data.frame(
    universe = universe_label, quadrant = quadrant,
    development_threshold = as.vector(n_dev), external_threshold = as.vector(n_ext),
    overlap = as.vector(overlap), expected_overlap = as.vector(n_dev * n_ext / N),
    log2_odds_ratio_Haldane = as.vector(log2(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))),
    log_p = as.vector(logp), minus_log10_p = as.vector(-logp / log(10)),
    stringsAsFactors = FALSE
  )
}

rrho_observed <- function(universe_genes, universe_label) {
  N <- length(universe_genes)
  step <- max(25L, round(sqrt(N)))
  du <- order_genes(dev_eff, universe_genes, "up")
  dd <- order_genes(dev_eff, universe_genes, "down")
  eu <- order_genes(ext_eff, universe_genes, "up")
  ed <- order_genes(ext_eff, universe_genes, "down")
  orders <- list(UU = list(du, eu), DD = list(dd, ed),
                 UD = list(du, ed), DU = list(dd, eu))
  maps <- do.call(rbind, lapply(names(orders), function(q) {
    rrho_quadrant(orders[[q]][[1]], orders[[q]][[2]], q, universe_label, step)
  }))
  maps$log_BH <- log_bh(maps$log_p)
  maps$minus_log10_BH <- -maps$log_BH / log(10)
  hot <- do.call(rbind, lapply(names(orders), function(q) {
    x <- maps[maps$quadrant == q, ]
    x$threshold_sum <- x$development_threshold + x$external_threshold
    h <- x[order(x$log_p, x$threshold_sum, x$development_threshold, x$external_threshold), ][1, ]
    og <- intersect(head(orders[[q]][[1]], h$development_threshold),
                    head(orders[[q]][[2]], h$external_threshold))
    data.frame(universe = universe_label, quadrant = q, N = N, stepsize = step,
               development_threshold = h$development_threshold,
               external_threshold = h$external_threshold,
               overlap = length(og), minus_log10_p = h$minus_log10_p,
               minus_log10_BH = h$minus_log10_BH,
               hotspot_genes = paste(sort(og), collapse = ";"))
  }))
  max_by_q <- setNames(hot$minus_log10_p, hot$quadrant)
  summary <- data.frame(
    universe = universe_label, N = N, stepsize = step,
    same_direction_statistic = max_by_q["UU"] + max_by_q["DD"],
    discordant_statistic = max_by_q["UD"] + max_by_q["DU"],
    stringsAsFactors = FALSE
  )
  list(map = maps, hotspots = hot, summary = summary)
}

full_rrho <- rrho_observed(genes, "all_genes")
depleted_rrho <- rrho_observed(noncycle, "non_E2F_G2M")
rrho_map <- rbind(full_rrho$map, depleted_rrho$map)
rrho_hotspots <- rbind(full_rrho$hotspots, depleted_rrho$hotspots)
rrho_summary <- rbind(full_rrho$summary, depleted_rrho$summary)
write.table(rrho_map, gzfile(file.path(res_dir, "wave78_RRHO_four_quadrant_grid.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Secondary conventional overlap at cohort BH < 0.05.
threshold_overlap <- do.call(rbind, lapply(c("up", "down"), function(direction) {
  if (direction == "up") {
    a <- dev_eff$gene_symbol[dev_eff$BH < 0.05 & dev_eff$coefficient_G3_minus_G2 > 0]
    b <- ext_eff$gene_symbol[ext_eff$BH < 0.05 & ext_eff$coefficient_G3_minus_G2 > 0]
  } else {
    a <- dev_eff$gene_symbol[dev_eff$BH < 0.05 & dev_eff$coefficient_G3_minus_G2 < 0]
    b <- ext_eff$gene_symbol[ext_eff$BH < 0.05 & ext_eff$coefficient_G3_minus_G2 < 0]
  }
  k <- length(intersect(a, b)); u <- length(union(a, b))
  data.frame(direction = direction, universe_n = length(genes), development_BH_lt_0_05_n = length(a),
             external_BH_lt_0_05_n = length(b), intersection_n = k,
             jaccard = if (u == 0) NA_real_ else k / u,
             hypergeometric_p = phyper(k - 1, length(a), length(genes) - length(a), length(b),
                                      lower.tail = FALSE))
}))
threshold_overlap$hypergeometric_BH <- p.adjust(threshold_overlap$hypergeometric_p, "BH")
write.table(threshold_overlap, file.path(res_dir, "wave78_thresholded_DE_overlap.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Hotspot membership and Hallmark enrichment.
hotspot_long <- list()
hallmark_enrichment <- list()
hh <- 0L; ee <- 0L
for (i in seq_len(nrow(rrho_hotspots))) {
  row <- rrho_hotspots[i, ]
  universe_genes <- if (row$universe == "all_genes") genes else noncycle
  hs <- if (nzchar(row$hotspot_genes)) strsplit(row$hotspot_genes, ";", fixed = TRUE)[[1]] else character()
  for (g in hs) {
    hh <- hh + 1L
    hotspot_long[[hh]] <- data.frame(universe = row$universe, quadrant = row$quadrant,
                                     gene_symbol = g, Core12 = g %in% core12,
                                     hallmark_E2F_or_G2M = g %in% cycle_union)
  }
  erows <- lapply(names(hallmarks), function(set_name) {
    gs <- intersect(hallmarks[[set_name]], universe_genes)
    k <- length(intersect(hs, gs))
    data.frame(universe = row$universe, quadrant = row$quadrant, hallmark = set_name,
               hotspot_n = length(hs), hallmark_covered_n = length(gs), overlap_n = k,
               p_value = phyper(k - 1, length(gs), length(universe_genes) - length(gs),
                                length(hs), lower.tail = FALSE))
  })
  erows <- do.call(rbind, erows)
  erows$BH_within_quadrant <- p.adjust(erows$p_value, "BH")
  ee <- ee + 1L; hallmark_enrichment[[ee]] <- erows
}
hotspot_long <- do.call(rbind, hotspot_long)
hallmark_enrichment <- do.call(rbind, hallmark_enrichment)
write.table(hotspot_long, file.path(res_dir, "wave78_RRHO_hotspot_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hallmark_enrichment, file.path(res_dir, "wave78_RRHO_hotspot_hallmark_enrichment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Permutation calibration: keep the development profile fixed and permute the
# external labels while preserving external sample covariance and class sizes.
rrho_summary_only <- function(dev_frame, ext_frame, universe_genes) {
  N <- length(universe_genes)
  step <- max(25L, round(sqrt(N)))
  orders <- list(
    UU = list(order_genes(dev_frame, universe_genes, "up"), order_genes(ext_frame, universe_genes, "up")),
    DD = list(order_genes(dev_frame, universe_genes, "down"), order_genes(ext_frame, universe_genes, "down")),
    UD = list(order_genes(dev_frame, universe_genes, "up"), order_genes(ext_frame, universe_genes, "down")),
    DU = list(order_genes(dev_frame, universe_genes, "down"), order_genes(ext_frame, universe_genes, "up"))
  )
  maxima <- vapply(orders, function(o) {
    x <- rrho_quadrant(o[[1]], o[[2]], "x", "x", step)
    max(x$minus_log10_p)
  }, numeric(1))
  c(same_direction_statistic = unname(maxima["UU"] + maxima["DD"]),
    discordant_statistic = unname(maxima["UD"] + maxima["DU"]))
}

fit_external_permuted <- function(labels) {
  grade <- factor(labels, levels = c("G2", "G3"))
  design <- model.matrix(~ grade)
  fit <- eBayes(lmFit(ext, design), trend = TRUE, robust = TRUE)
  beta <- fit$coefficients[, "gradeG3"]
  p <- fit$p.value[, "gradeG3"]
  std_beta <- (rowMeans(ext[, labels == "G3", drop = FALSE]) -
                 rowMeans(ext[, labels == "G2", drop = FALSE])) / ext_sd
  data.frame(gene_symbol = genes, coefficient_G3_minus_G2 = beta,
             standardized_grade_beta = std_beta,
             rank_metric = sign(beta) * -log10(pmax(p, .Machine$double.xmin)))
}

B_perm <- 1000L
perm_metrics <- vector("list", B_perm)
progress_file <- file.path(res_dir, "wave78_progress.txt")
for (b in seq_len(B_perm)) {
  labels <- sample(ext_meta$grade_canonical, replace = FALSE)
  pe <- fit_external_permuted(labels)
  pstd <- setNames(pe$standardized_grade_beta, pe$gene_symbol)
  cm <- metric_once(pstd, b)
  full_stat <- rrho_summary_only(dev_eff, pe, genes)
  dep_stat <- rrho_summary_only(dev_eff, pe, noncycle)
  cm$rrho_full_same_direction <- full_stat["same_direction_statistic"]
  cm$rrho_full_discordant <- full_stat["discordant_statistic"]
  cm$rrho_noncycle_same_direction <- dep_stat["same_direction_statistic"]
  cm$rrho_noncycle_discordant <- dep_stat["discordant_statistic"]
  perm_metrics[[b]] <- cm
  if (b == 1L || b %% 10L == 0L) {
    writeLines(sprintf("permutations_complete\t%d\t%d", b, B_perm), progress_file)
  }
}
permutations <- do.call(rbind, perm_metrics)
write.table(permutations, gzfile(file.path(res_dir, "wave78_external_label_permutations.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE)

concordance <- merge(observed_concordance, boot_summary, by = "stratum", sort = FALSE)
concordance$rho_permutation_p_one_sided <- vapply(concordance$stratum, function(s) {
  null <- permutations$spearman_rho[permutations$stratum == s]
  obs <- concordance$spearman_rho[concordance$stratum == s]
  (1 + sum(null >= obs)) / (B_perm + 1)
}, numeric(1))
concordance$same_direction_permutation_p_one_sided <- vapply(concordance$stratum, function(s) {
  null <- permutations$same_direction_fraction[permutations$stratum == s]
  obs <- concordance$same_direction_fraction[concordance$stratum == s]
  (1 + sum(null >= obs)) / (B_perm + 1)
}, numeric(1))
concordance$rho_permutation_p_BH <- p.adjust(concordance$rho_permutation_p_one_sided, "BH")
concordance$same_direction_permutation_p_BH <- p.adjust(concordance$same_direction_permutation_p_one_sided, "BH")
write.table(concordance, file.path(res_dir, "wave78_effect_concordance_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

rrho_summary$empirical_same_direction_p <- vapply(rrho_summary$universe, function(u) {
  obs <- rrho_summary$same_direction_statistic[rrho_summary$universe == u]
  null <- if (u == "all_genes") {
    permutations$rrho_full_same_direction[permutations$stratum == "all_genes"]
  } else {
    permutations$rrho_noncycle_same_direction[permutations$stratum == "all_genes"]
  }
  (1 + sum(null >= obs)) / (B_perm + 1)
}, numeric(1))
rrho_summary$empirical_discordant_p <- vapply(rrho_summary$universe, function(u) {
  obs <- rrho_summary$discordant_statistic[rrho_summary$universe == u]
  null <- if (u == "all_genes") {
    permutations$rrho_full_discordant[permutations$stratum == "all_genes"]
  } else {
    permutations$rrho_noncycle_discordant[permutations$stratum == "all_genes"]
  }
  (1 + sum(null >= obs)) / (B_perm + 1)
}, numeric(1))
write.table(rrho_summary, file.path(res_dir, "wave78_RRHO_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rrho_hotspots[, setdiff(names(rrho_hotspots), "hotspot_genes")],
            file.path(res_dir, "wave78_RRHO_hotspot_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

all_row <- concordance[concordance$stratum == "all_genes", ]
noncycle_row <- concordance[concordance$stratum == "non_E2F_G2M", ]
full_row <- rrho_summary[rrho_summary$universe == "all_genes", ]
dep_row <- rrho_summary[rrho_summary$universe == "non_E2F_G2M", ]
if (all_row$rho_ci_low > 0 && full_row$empirical_same_direction_p <= 0.05 &&
    noncycle_row$rho_ci_low > 0 && dep_row$empirical_same_direction_p <= 0.05) {
  decision <- "BROAD_TRANSCRIPTOME_CONCORDANCE"
} else if (all_row$rho_ci_low > 0 && full_row$empirical_same_direction_p <= 0.05 &&
           (noncycle_row$rho_ci_low <= 0 || dep_row$empirical_same_direction_p > 0.05)) {
  decision <- "CELL_CYCLE_DOMINANT_CONCORDANCE"
} else if (all_row$rho_ci_low <= 0 || full_row$empirical_same_direction_p > 0.05) {
  decision <- "NO_DEMONSTRATED_CONCORDANCE"
} else {
  decision <- "MIXED_CONCORDANCE"
}

decision_record <- list(
  status = "WAVE78_COMPLETE_POST_EXTERNAL_TRANSCRIPTOME_AUDIT",
  decision = decision,
  main_figure_eligible = identical(decision, "BROAD_TRANSCRIPTOME_CONCORDANCE"),
  frozen_universe_n = length(genes),
  cycle_union_n = length(cycle_union),
  all_gene_spearman = all_row$spearman_rho,
  all_gene_spearman_bootstrap_ci = unname(c(all_row$rho_ci_low, all_row$rho_ci_high)),
  all_gene_same_direction_fraction = all_row$same_direction_fraction,
  full_rrho_same_direction_empirical_p = full_row$empirical_same_direction_p,
  noncycle_spearman = noncycle_row$spearman_rho,
  noncycle_spearman_bootstrap_ci = unname(c(noncycle_row$rho_ci_low, noncycle_row$rho_ci_high)),
  noncycle_rrho_same_direction_empirical_p = dep_row$empirical_same_direction_p,
  permutations = B_perm,
  external_patient_bootstraps = B_boot,
  claim_limit = "Post-external cross-platform association; no causal, direct-CIN, diagnostic or clinical-utility claim."
)
write_json(decision_record, file.path(res_dir, "wave78_decision_gate.json"),
           auto_unbox = TRUE, pretty = TRUE, digits = 14)

environment <- list(
  R = R.version.string,
  platform = R.version$platform,
  limma = as.character(packageVersion("limma")),
  digest = as.character(packageVersion("digest")),
  jsonlite = as.character(packageVersion("jsonlite")),
  seed = 780026,
  command = "Rscript scripts/wave78/01_run_cross_cohort_transcriptome_concordance.R"
)
write_json(environment, file.path(res_dir, "wave78_environment.json"), auto_unbox = TRUE, pretty = TRUE)
writeLines(paste("WAVE78_COMPLETE", decision,
                 if (decision == "BROAD_TRANSCRIPTOME_CONCORDANCE") "MAIN_FIGURE_ELIGIBLE" else "SUPPLEMENT_ONLY",
                 sep = "\t"), file.path(res_dir, "wave78_status.txt"))
writeLines("permutations_complete\t1000\t1000", progress_file)

outputs <- list.files(res_dir, full.names = TRUE)
outputs <- outputs[basename(outputs) != "wave78_output_manifest.tsv"]
manifest <- data.frame(
  file = basename(outputs), bytes = file.info(outputs)$size,
  sha256 = vapply(outputs, function(x) digest(x, file = TRUE, algo = "sha256"), character(1))
)
write.table(manifest, file.path(res_dir, "wave78_output_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("WAVE78_COMPLETE\n")
cat("Decision:", decision, "\n")
cat("All-gene rho:", format(all_row$spearman_rho, digits = 5), "\n")
cat("Non-cycle rho:", format(noncycle_row$spearman_rho, digits = 5), "\n")
cat("Full RRHO empirical P:", format(full_row$empirical_same_direction_p, digits = 5), "\n")
cat("Non-cycle RRHO empirical P:", format(dep_row$empirical_same_direction_p, digits = 5), "\n")
