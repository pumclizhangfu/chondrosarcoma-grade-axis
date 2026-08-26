#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(DNAcopy))

soft_path <- "metadata/raw/gse12439/GSE12439_family.soft.gz"
case_path <- "config/wave68_gse12439_cna_case_lock.tsv"
threshold_path <- "config/wave68_gse12439_case_thresholds.tsv"
out_dir <- "results/wave68_gse12439_cna"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

case_lock <- read.delim(case_path, check.names = FALSE)
thresholds <- read.delim(threshold_path, check.names = FALSE)
case_lock <- merge(case_lock, thresholds, by = "case_number", all.x = TRUE, sort = FALSE)
case_lock <- case_lock[match(read.delim(case_path)$case_number, case_lock$case_number), ]
stopifnot(nrow(case_lock) == 24L, !anyNA(case_lock$gain_threshold), !anyNA(case_lock$loss_threshold))

message("Reading GEO SOFT...")
soft <- readLines(gzfile(soft_path), warn = FALSE)

block_bounds <- function(lines, marker, value, next_marker) {
  start <- which(lines == paste0(marker, " = ", value))
  if (length(start) != 1L) stop("Expected one block for ", value, "; found ", length(start))
  later <- which(seq_along(lines) > start & grepl(next_marker, lines))
  end <- if (length(later)) later[1] - 1L else length(lines)
  c(start, end)
}

read_soft_table <- function(lines, bounds, begin_tag, end_tag) {
  idx <- seq.int(bounds[1], bounds[2])
  begin <- idx[which(lines[idx] == begin_tag)]
  end <- idx[which(lines[idx] == end_tag)]
  if (length(begin) != 1L || length(end) != 1L || end <= begin + 1L) {
    stop("Malformed SOFT table between lines ", bounds[1], " and ", bounds[2])
  }
  payload <- lines[(begin + 1L):(end - 1L)]
  read.delim(text = paste(payload, collapse = "\n"), check.names = FALSE,
             na.strings = c("", "null", "NA"), quote = "", comment.char = "")
}

read_platform <- function(gpl) {
  b <- block_bounds(soft, "^PLATFORM", gpl, "^\\^(PLATFORM|SAMPLE) = ")
  x <- read_soft_table(soft, b, "!platform_table_begin", "!platform_table_end")
  if (gpl == "GPL4723") {
    out <- data.frame(
      ID_REF = as.character(x$ID),
      chr = suppressWarnings(as.integer(x$CHR)),
      start = suppressWarnings(as.numeric(x$START)),
      end = suppressWarnings(as.numeric(x$END))
    )
  } else if (gpl == "GPL7203") {
    loc <- as.character(x$CHROMOSOMAL_LOCATION)
    m <- regexec("^chr([0-9]+):0*([0-9]+)-0*([0-9]+)$", loc)
    z <- regmatches(loc, m)
    chr <- vapply(z, function(y) if (length(y) == 4L) y[2] else NA_character_, character(1))
    st <- vapply(z, function(y) if (length(y) == 4L) y[3] else NA_character_, character(1))
    en <- vapply(z, function(y) if (length(y) == 4L) y[4] else NA_character_, character(1))
    out <- data.frame(
      ID_REF = as.character(x$ID),
      chr = suppressWarnings(as.integer(chr)),
      start = suppressWarnings(as.numeric(st)),
      end = suppressWarnings(as.numeric(en))
    )
  } else {
    stop("Unsupported platform: ", gpl)
  }
  out$mid <- floor((out$start + out$end) / 2)
  out <- out[!is.na(out$chr) & out$chr >= 1 & out$chr <= 22 & !is.na(out$mid), ]
  out[!duplicated(out$ID_REF), ]
}

platform_map <- list(
  GPL4723_BAC = read_platform("GPL4723"),
  GPL7203_Agilent = read_platform("GPL7203")
)

read_sample <- function(gsm, platform) {
  b <- block_bounds(soft, "^SAMPLE", gsm, "^\\^SAMPLE = ")
  x <- read_soft_table(soft, b, "!sample_table_begin", "!sample_table_end")
  x <- x[, c("ID_REF", "VALUE")]
  x$ID_REF <- as.character(x$ID_REF)
  x$VALUE <- suppressWarnings(as.numeric(x$VALUE))
  y <- merge(platform_map[[platform]], x, by = "ID_REF", all = FALSE, sort = FALSE)
  y <- y[is.finite(y$VALUE) & is.finite(y$mid), ]
  n_input_mapped <- nrow(y)
  y <- aggregate(VALUE ~ chr + mid, data = y, FUN = median)
  y <- y[order(y$chr, y$mid), ]
  y$centered_value <- y$VALUE - median(y$VALUE, na.rm = TRUE)
  attr(y, "n_input_mapped") <- n_input_mapped
  y
}

message("Parsing 24 locked samples...")
sample_data <- setNames(vector("list", nrow(case_lock)), case_lock$gsm)
for (i in seq_len(nrow(case_lock))) {
  sample_data[[case_lock$gsm[i]]] <- read_sample(case_lock$gsm[i], case_lock$platform[i])
}

mapped_counts <- vapply(sample_data, nrow, integer(1))
input_mapped_counts <- vapply(sample_data, function(x) attr(x, "n_input_mapped"), integer(1))
platform_medians <- tapply(mapped_counts, case_lock$platform, median)
case_lock$n_input_mapped_autosomal_probes <- input_mapped_counts[case_lock$gsm]
case_lock$n_mapped_autosomal_probes <- mapped_counts[case_lock$gsm]
case_lock$platform_median_mapped_probes <- as.numeric(platform_medians[case_lock$platform])
case_lock$coverage_ratio <- case_lock$n_mapped_autosomal_probes / case_lock$platform_median_mapped_probes
case_lock$qc_pass <- case_lock$n_mapped_autosomal_probes >= 10000 & case_lock$coverage_ratio >= 0.80

segment_one <- function(row) {
  dat <- sample_data[[row$gsm]]
  cna <- CNA(
    genomdat = dat$centered_value,
    chrom = dat$chr,
    maploc = dat$mid,
    data.type = "logratio",
    sampleid = row$gsm
  )
  cna_smoothed <- smooth.CNA(cna)
  fit <- segment(
    cna_smoothed,
    alpha = 0.01,
    min.width = 5,
    undo.splits = "sdundo",
    undo.SD = 1.0,
    verbose = 0
  )
  seg <- fit$output
  names(seg)[names(seg) == "chrom"] <- "chr"
  seg$case_number <- row$case_number
  seg$gsm <- row$gsm
  seg$grade <- row$grade
  seg$platform <- row$platform
  seg$segment_length_bp <- pmax(0, seg$loc.end - seg$loc.start)
  seg$passes_500kb <- seg$segment_length_bp >= 500000
  seg$call <- 0L
  seg$call[seg$passes_500kb & seg$seg.mean > row$gain_threshold] <- 1L
  seg$call[seg$passes_500kb & seg$seg.mean < row$loss_threshold] <- -1L

  total_grid <- 0L
  altered_grid <- 0L
  gain_grid <- 0L
  loss_grid <- 0L
  for (ch in 1:22) {
    chr_dat <- dat[dat$chr == ch, ]
    if (!nrow(chr_dat)) next
    grid <- seq(min(chr_dat$mid), max(chr_dat$mid), by = 50000)
    calls <- integer(length(grid))
    chr_seg <- seg[seg$chr == ch & seg$passes_500kb, ]
    if (nrow(chr_seg)) {
      for (j in seq_len(nrow(chr_seg))) {
        hit <- grid >= chr_seg$loc.start[j] & grid <= chr_seg$loc.end[j]
        calls[hit] <- chr_seg$call[j]
      }
    }
    total_grid <- total_grid + length(grid)
    altered_grid <- altered_grid + sum(calls != 0L)
    gain_grid <- gain_grid + sum(calls == 1L)
    loss_grid <- loss_grid + sum(calls == -1L)
  }

  metric <- data.frame(
    case_number = row$case_number,
    gsm = row$gsm,
    grade = row$grade,
    platform = row$platform,
    primary_bac_analysis = row$primary_bac_analysis,
    all_platform_sensitivity = row$all_platform_sensitivity,
    n_input_mapped_autosomal_probes = row$n_input_mapped_autosomal_probes,
    n_mapped_autosomal_probes = row$n_mapped_autosomal_probes,
    n_collapsed_duplicate_probes = row$n_input_mapped_autosomal_probes - row$n_mapped_autosomal_probes,
    coverage_ratio = row$coverage_ratio,
    qc_pass = row$qc_pass,
    gain_threshold = row$gain_threshold,
    loss_threshold = row$loss_threshold,
    n_cbs_segments = nrow(seg),
    n_altered_segments_500kb = sum(seg$call != 0L),
    callable_50kb_grid_points = total_grid,
    altered_50kb_grid_points = altered_grid,
    genome_altered_fraction = altered_grid / total_grid,
    gain_fraction = gain_grid / total_grid,
    loss_fraction = loss_grid / total_grid
  )
  list(metric = metric, segments = seg)
}

message("Running CBS segmentation...")
fits <- vector("list", nrow(case_lock))
for (i in seq_len(nrow(case_lock))) {
  message("  ", i, "/", nrow(case_lock), " ", case_lock$gsm[i], " case ", case_lock$case_number[i])
  fits[[i]] <- segment_one(case_lock[i, ])
}

metrics <- do.call(rbind, lapply(fits, `[[`, "metric"))
segments <- do.call(rbind, lapply(fits, `[[`, "segments"))

exact_rank_test <- function(x_g3, x_g2) {
  x <- c(x_g3, x_g2)
  ranks <- rank(x, ties.method = "average")
  k <- length(x_g3)
  obs <- sum(ranks[seq_len(k)])
  null <- colSums(matrix(ranks[combn(length(x), k)], nrow = k))
  mu <- k * (length(x) + 1) / 2
  p <- mean(abs(null - mu) >= abs(obs - mu) - 1e-12)
  c(rank_sum_g3 = obs, exact_two_sided_p = p, n_permutations = length(null))
}

summarize_comparison <- function(dat, label) {
  dat <- dat[dat$qc_pass, ]
  g3 <- dat$genome_altered_fraction[dat$grade == "G3"]
  g2 <- dat$genome_altered_fraction[dat$grade == "G2"]
  ex <- exact_rank_test(g3, g2)
  diff_matrix <- outer(g3, g2, "-")
  cliff <- mean(sign(diff_matrix))
  hl <- median(diff_matrix)
  median_diff <- median(g3) - median(g2)

  set.seed(20260825)
  boot <- replicate(10000, {
    bg3 <- sample(g3, length(g3), replace = TRUE)
    bg2 <- sample(g2, length(g2), replace = TRUE)
    bd <- outer(bg3, bg2, "-")
    c(median_diff = median(bg3) - median(bg2), cliff_delta = mean(sign(bd)), hl_shift = median(bd))
  })
  cis <- apply(boot, 1, quantile, probs = c(0.025, 0.975), names = FALSE)

  data.frame(
    analysis = label,
    n_g2 = length(g2),
    n_g3 = length(g3),
    median_g2_gaf = median(g2),
    median_g3_gaf = median(g3),
    median_difference_g3_minus_g2 = median_diff,
    median_difference_ci_low = cis[1, "median_diff"],
    median_difference_ci_high = cis[2, "median_diff"],
    hodges_lehmann_pairwise_shift = hl,
    hodges_lehmann_ci_low = cis[1, "hl_shift"],
    hodges_lehmann_ci_high = cis[2, "hl_shift"],
    cliff_delta = cliff,
    cliff_delta_ci_low = cis[1, "cliff_delta"],
    cliff_delta_ci_high = cis[2, "cliff_delta"],
    rank_sum_g3 = unname(ex["rank_sum_g3"]),
    exact_two_sided_p = unname(ex["exact_two_sided_p"]),
    exact_permutations = unname(ex["n_permutations"])
  )
}

primary <- metrics[metrics$primary_bac_analysis == TRUE, ]
sensitivity <- metrics[metrics$all_platform_sensitivity == TRUE, ]
stats <- rbind(
  summarize_comparison(primary, "primary_BAC_only"),
  summarize_comparison(sensitivity, "sensitivity_all_platforms")
)

summarize_secondary <- function(dat, label) {
  dat <- dat[dat$qc_pass, ]
  g3 <- dat$n_altered_segments_500kb[dat$grade == "G3"]
  g2 <- dat$n_altered_segments_500kb[dat$grade == "G2"]
  ex <- exact_rank_test(g3, g2)
  d <- outer(g3, g2, "-")
  data.frame(
    analysis = label,
    endpoint = "n_altered_segments_500kb",
    n_g2 = length(g2),
    n_g3 = length(g3),
    median_g2 = median(g2),
    median_g3 = median(g3),
    median_difference_g3_minus_g2 = median(g3) - median(g2),
    hodges_lehmann_pairwise_shift = median(d),
    cliff_delta = mean(sign(d)),
    rank_sum_g3 = unname(ex["rank_sum_g3"]),
    exact_two_sided_p = unname(ex["exact_two_sided_p"]),
    exact_permutations = unname(ex["n_permutations"])
  )
}

secondary_stats <- rbind(
  summarize_secondary(primary, "primary_BAC_only"),
  summarize_secondary(sensitivity, "sensitivity_all_platforms")
)

qc <- data.frame(
  platform = names(platform_medians),
  platform_median_mapped_probes = as.numeric(platform_medians),
  locked_n = vapply(names(platform_medians), function(z) sum(case_lock$platform == z), integer(1)),
  qc_pass_n = vapply(names(platform_medians), function(z) sum(case_lock$platform == z & case_lock$qc_pass), integer(1))
)

write.table(metrics, file.path(out_dir, "wave68_sample_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(segments, file.path(out_dir, "wave68_cbs_segments.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(stats, file.path(out_dir, "wave68_primary_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(secondary_stats, file.path(out_dir, "wave68_secondary_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(qc, file.path(out_dir, "wave68_qc_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  paste0("R=", R.version.string),
  paste0("DNAcopy=", as.character(packageVersion("DNAcopy"))),
  "CBS alpha=0.01; min.width=5; undo.splits=sdundo; undo.SD=1.0",
  "grid=50kb; minimum called segment=500kb; autosomes only",
  "seed=20260825; bootstrap replicates=10000"
), file.path(out_dir, "wave68_session_info.txt"))

message("Completed. Primary exact P = ", signif(stats$exact_two_sided_p[1], 4),
        "; median G2/G3 GAF = ", signif(stats$median_g2_gaf[1], 4), "/", signif(stats$median_g3_gaf[1], 4))
