#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, timeout = 600)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]))
root <- normalizePath(file.path(dirname(script_path), "../.."))
.libPaths(c(file.path(root, "environment/gate14-r-library"), .libPaths()))

suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(gridExtra)
  library(Rsamtools)
})

result_dir <- file.path(root, "results/gate14")
figure_dir <- file.path(root, "figures/gate14")
cache_dir <- file.path(result_dir, "eqtl_catalogue_cache")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

annotation <- fread(file.path(result_dir, "gate14_frozen_gene_annotation.tsv"))
sentinels <- fread(file.path(result_dir, "gate14_sentinel_instruments.tsv"))
wald <- fread(file.path(result_dir, "gate14_wald_screen.tsv"))
outcome <- fread(file.path(result_dir, "gate14_finngen_evaluable_gene_regions.tsv.gz"))
palette <- fread(file.path(root, "config/gate14_published_palette.tsv"))
pcol <- setNames(palette$hex, palette$palette_id)

# ragg cannot create PNGs when the parent path is non-ASCII under the forced C
# locale in this runtime. Cairo writes the identical ggplot safely here.
gate14_png <- function(filename, width, height, units = "in", res = 300, ...) {
  grDevices::png(
    filename = filename, width = width, height = height, units = units,
    res = res, type = "cairo", ...
  )
}

evaluable <- sentinels[instrument_status == "EVALUABLE", gene_symbol]
annotation <- annotation[gene_symbol %in% evaluable]
annotation[, gene_order := seq_len(.N)]
stopifnot(nrow(annotation) == 13L, nrow(wald) == 13L)

tissues <- data.table(
  tissue = c("GTEx_muscle", "GTEx_fibroblast"),
  dataset_id = c("QTD000281", "QTD000216"),
  sample_size = c(702L, 483L),
  url = c(
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000281/QTD000281.all.tsv.gz",
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000216/QTD000216.all.tsv.gz"
  )
)

qtl_columns <- c(
  "molecular_trait_id", "chromosome", "position", "ref", "alt",
  "variant", "ma_samples", "maf", "pvalue", "beta", "se", "type",
  "ac", "an", "r2", "molecular_trait_object_id", "gene_id",
  "median_tpm", "rsid"
)

clean_ensembl <- function(x) sub("\\..*$", "", x)

fetch_target_qtl <- function(gene_row, tissue_row) {
  cache_path <- file.path(
    cache_dir,
    paste0(tissue_row$dataset_id, "_", gene_row$gene_symbol, "_target_gene.tsv.gz")
  )
  if (file.exists(cache_path)) {
    cached <- fread(cache_path)
    message("CACHE ", gene_row$gene_symbol, " / ", tissue_row$tissue,
            " : ", nrow(cached), " target-gene rows")
    return(cached)
  }

  region <- GRanges(
    seqnames = as.character(gene_row$chr),
    ranges = IRanges(
      start = as.integer(gene_row$window_start_grch38),
      end = as.integer(gene_row$window_end_grch38)
    )
  )

  lines <- NULL
  last_error <- NULL
  for (attempt in seq_len(3L)) {
    if (attempt > 1L) Sys.sleep(2 * attempt)
    message("FETCH ", gene_row$gene_symbol, " / ", tissue_row$tissue,
            " attempt ", attempt)
    fetched <- tryCatch({
      tbx <- TabixFile(tissue_row$url)
      values <- unlist(scanTabix(tbx, param = region), use.names = FALSE)
      try(close(tbx), silent = TRUE)
      values
    }, error = function(e) {
      last_error <<- conditionMessage(e)
      NULL
    })
    if (!is.null(fetched)) {
      lines <- fetched
      break
    }
  }
  if (is.null(lines)) stop("Tabix fetch failed: ", last_error)

  if (!length(lines)) {
    target <- as.data.table(setNames(replicate(length(qtl_columns),
      logical(0), simplify = FALSE), qtl_columns))
  } else {
    raw <- fread(
      text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE,
      col.names = qtl_columns, showProgress = FALSE
    )
    raw[, gene_id_clean := clean_ensembl(gene_id)]
    target <- raw[gene_id_clean == gene_row$ensembl_gene_id]
  }
  fwrite(target, cache_path, sep = "\t", compress = "gzip", na = "NA")
  message("FETCHED ", gene_row$gene_symbol, " / ", tissue_row$tissue,
          " : ", length(lines), " regional rows; ", nrow(target),
          " target-gene rows")
  Sys.sleep(2)
  target
}

harmonize_region <- function(qtl, out, chrom) {
  if (!nrow(qtl) || !nrow(out)) return(data.table())
  q <- copy(qtl)
  y <- copy(out)

  q[, `:=`(
    chromosome = sub("^chr", "", as.character(chromosome)),
    position = as.integer(position), ref = toupper(ref), alt = toupper(alt),
    qtl_rsid = as.character(rsid),
    qtl_beta = as.numeric(beta), qtl_se = as.numeric(se),
    qtl_maf = as.numeric(maf), qtl_p = as.numeric(pvalue)
  )]
  q <- q[
    chromosome == as.character(chrom) &
      nchar(ref) == 1L & nchar(alt) == 1L & ref %chin% c("A", "C", "G", "T") &
      alt %chin% c("A", "C", "G", "T") & ref != alt &
      is.finite(qtl_beta) & is.finite(qtl_se) & qtl_se > 0 &
      is.finite(qtl_maf) & qtl_maf > 0 & qtl_maf <= 0.5 &
      is.finite(qtl_p) & qtl_p >= 0
  ]
  setorder(q, qtl_p)
  q <- unique(q, by = c("chromosome", "position", "ref", "alt"))
  q <- q[, .(chromosome, position, ref, alt, qtl_rsid, qtl_beta,
             qtl_se, qtl_maf, qtl_p)]

  y[, `:=`(
    chromosome = sub("^chr", "", as.character(chrom)),
    position = as.integer(pos), out_ref = toupper(ref), out_alt = toupper(alt),
    outcome_beta_raw = as.numeric(beta), outcome_se = as.numeric(sebeta),
    outcome_af_alt_raw = as.numeric(af_alt), outcome_p = as.numeric(pval)
  )]
  y <- y[
    chromosome == as.character(chrom) &
      nchar(out_ref) == 1L & nchar(out_alt) == 1L &
      out_ref %chin% c("A", "C", "G", "T") & out_alt %chin% c("A", "C", "G", "T") &
      out_ref != out_alt & is.finite(outcome_beta_raw) &
      is.finite(outcome_se) & outcome_se > 0 &
      is.finite(outcome_af_alt_raw) & outcome_af_alt_raw > 0 & outcome_af_alt_raw < 1 &
      is.finite(outcome_p) & outcome_p >= 0
  ]
  setorder(y, outcome_p)
  y <- unique(y, by = c("chromosome", "position", "out_ref", "out_alt"))
  y <- y[, .(chromosome, position, out_ref, out_alt, outcome_beta_raw,
             outcome_se, outcome_af_alt_raw, outcome_p)]

  joined <- merge(q, y, by = c("chromosome", "position"), allow.cartesian = TRUE)
  joined[, allele_match := fifelse(
    ref == out_ref & alt == out_alt, "DIRECT",
    fifelse(ref == out_alt & alt == out_ref, "SWAPPED", "INCOMPATIBLE")
  )]
  joined <- joined[allele_match != "INCOMPATIBLE"]
  joined[, `:=`(
    outcome_beta = fifelse(allele_match == "DIRECT", outcome_beta_raw, -outcome_beta_raw),
    outcome_af_alt = fifelse(
      allele_match == "DIRECT", outcome_af_alt_raw, 1 - outcome_af_alt_raw
    )
  )]
  joined[, outcome_maf := pmin(outcome_af_alt, 1 - outcome_af_alt)]
  joined[, snp_key := paste(chromosome, position, ref, alt, sep = ":")]
  setorder(joined, qtl_p, outcome_p)
  unique(joined, by = "snp_key")
}

summary_rows <- list()
harmonized_rows <- list()
pair_index <- 0L

for (i in seq_len(nrow(annotation))) {
  gene_row <- annotation[i]
  out_gene <- outcome[gene_symbol == gene_row$gene_symbol]
  for (j in seq_len(nrow(tissues))) {
    tissue_row <- tissues[j]
    pair_index <- pair_index + 1L
    message("COLOC ", pair_index, "/", nrow(annotation) * nrow(tissues),
            " : ", gene_row$gene_symbol, " / ", tissue_row$tissue)

    qtl <- tryCatch(
      fetch_target_qtl(gene_row, tissue_row),
      error = function(e) structure(data.table(), fetch_error = conditionMessage(e))
    )
    fetch_error <- attr(qtl, "fetch_error")
    if (!is.null(fetch_error)) {
      summary_rows[[pair_index]] <- data.table(
        gene_symbol = gene_row$gene_symbol, frozen_family = gene_row$frozen_family,
        tissue = tissue_row$tissue, dataset_id = tissue_row$dataset_id,
        exposure_n = tissue_row$sample_size, n_qtl_target_rows = NA_integer_,
        n_overlap = 0L, PP.H0 = NA_real_, PP.H1 = NA_real_, PP.H2 = NA_real_,
        PP.H3 = NA_real_, PP.H4 = NA_real_, H4_over_H3_H4 = NA_real_,
        lead_shared_snp = NA_character_, lead_qtl_p = NA_real_,
        lead_qtl_beta = NA_real_, lead_outcome_beta = NA_real_,
        tissue_wald_direction_concordant = NA,
        coloc_status = "FETCH_ERROR", causal_upgrade_coloc_pass = FALSE,
        detail = fetch_error
      )
      next
    }

    matched <- harmonize_region(qtl, out_gene, gene_row$chr)
    if (nrow(matched)) {
      matched[, `:=`(
        gene_symbol = gene_row$gene_symbol,
        frozen_family = gene_row$frozen_family,
        tissue = tissue_row$tissue,
        dataset_id = tissue_row$dataset_id
      )]
      harmonized_rows[[length(harmonized_rows) + 1L]] <- matched[, .(
        gene_symbol, frozen_family, tissue, dataset_id, chromosome, position,
        ref, alt, snp_key, rsid = qtl_rsid, allele_match, qtl_beta, qtl_se, qtl_maf,
        qtl_p, outcome_beta, outcome_se, outcome_af_alt, outcome_maf, outcome_p
      )]
    }

    if (nrow(matched) < 100L) {
      summary_rows[[pair_index]] <- data.table(
        gene_symbol = gene_row$gene_symbol, frozen_family = gene_row$frozen_family,
        tissue = tissue_row$tissue, dataset_id = tissue_row$dataset_id,
        exposure_n = tissue_row$sample_size, n_qtl_target_rows = nrow(qtl),
        n_overlap = nrow(matched), PP.H0 = NA_real_, PP.H1 = NA_real_,
        PP.H2 = NA_real_, PP.H3 = NA_real_, PP.H4 = NA_real_,
        H4_over_H3_H4 = NA_real_, lead_shared_snp = NA_character_,
        lead_qtl_p = NA_real_, lead_qtl_beta = NA_real_,
        lead_outcome_beta = NA_real_, tissue_wald_direction_concordant = NA,
        coloc_status = "NOT_EVALUABLE_LT100_OVERLAP",
        causal_upgrade_coloc_pass = FALSE,
        detail = "Frozen minimum of 100 harmonized regional SNPs not met"
      )
      next
    }

    coloc_fit <- tryCatch(
      coloc.abf(
        dataset1 = list(
          beta = matched$qtl_beta, varbeta = matched$qtl_se^2,
          snp = matched$snp_key, position = matched$position,
          MAF = matched$qtl_maf, N = as.numeric(tissue_row$sample_size),
          type = "quant"
        ),
        dataset2 = list(
          beta = matched$outcome_beta, varbeta = matched$outcome_se^2,
          snp = matched$snp_key, position = matched$position,
          MAF = matched$outcome_maf, N = 372323,
          s = 164 / 372323, type = "cc"
        ),
        p1 = 1e-4, p2 = 1e-4, p12 = 1e-5
      ),
      error = function(e) structure(list(), coloc_error = conditionMessage(e))
    )
    coloc_error <- attr(coloc_fit, "coloc_error")
    if (!is.null(coloc_error)) {
      summary_rows[[pair_index]] <- data.table(
        gene_symbol = gene_row$gene_symbol, frozen_family = gene_row$frozen_family,
        tissue = tissue_row$tissue, dataset_id = tissue_row$dataset_id,
        exposure_n = tissue_row$sample_size, n_qtl_target_rows = nrow(qtl),
        n_overlap = nrow(matched), PP.H0 = NA_real_, PP.H1 = NA_real_,
        PP.H2 = NA_real_, PP.H3 = NA_real_, PP.H4 = NA_real_,
        H4_over_H3_H4 = NA_real_, lead_shared_snp = NA_character_,
        lead_qtl_p = NA_real_, lead_qtl_beta = NA_real_,
        lead_outcome_beta = NA_real_, tissue_wald_direction_concordant = NA,
        coloc_status = "COLOC_ERROR", causal_upgrade_coloc_pass = FALSE,
        detail = coloc_error
      )
      next
    }

    cs <- coloc_fit$summary
    pp3 <- unname(cs[["PP.H3.abf"]])
    pp4 <- unname(cs[["PP.H4.abf"]])
    ratio <- if (is.finite(pp3 + pp4) && pp3 + pp4 > 0) pp4 / (pp3 + pp4) else NA_real_
    lead <- matched[which.min(qtl_p)]
    wald_sign <- sign(wald[gene_symbol == gene_row$gene_symbol, beta_wald])
    tissue_sign <- sign(lead$outcome_beta / lead$qtl_beta)
    concordant <- is.finite(wald_sign) && is.finite(tissue_sign) && wald_sign == tissue_sign
    pass <- is.finite(pp4) && pp4 >= 0.70 && is.finite(ratio) && ratio >= 0.80

    summary_rows[[pair_index]] <- data.table(
      gene_symbol = gene_row$gene_symbol, frozen_family = gene_row$frozen_family,
      tissue = tissue_row$tissue, dataset_id = tissue_row$dataset_id,
      exposure_n = tissue_row$sample_size, n_qtl_target_rows = nrow(qtl),
      n_overlap = nrow(matched), PP.H0 = unname(cs[["PP.H0.abf"]]),
      PP.H1 = unname(cs[["PP.H1.abf"]]), PP.H2 = unname(cs[["PP.H2.abf"]]),
      PP.H3 = pp3, PP.H4 = pp4, H4_over_H3_H4 = ratio,
      lead_shared_snp = lead$snp_key, lead_qtl_p = lead$qtl_p,
      lead_qtl_beta = lead$qtl_beta, lead_outcome_beta = lead$outcome_beta,
      tissue_wald_direction_concordant = concordant,
      coloc_status = if (pass) "COLOC_PASS" else "COLOC_FAIL",
      causal_upgrade_coloc_pass = pass,
      detail = "Untruncated GTEx regional cis-QTL; exact or swapped REF/ALT harmonization"
    )
    message("RESULT ", gene_row$gene_symbol, " / ", tissue_row$tissue,
            " n=", nrow(matched), " PP.H4=", signif(pp4, 4),
            " H4/(H3+H4)=", signif(ratio, 4), " status=",
            if (pass) "PASS" else "FAIL")
  }
}

coloc_summary <- rbindlist(summary_rows, fill = TRUE)
coloc_summary[, gene_order := match(gene_symbol, annotation$gene_symbol)]
setorder(coloc_summary, gene_order, tissue)
coloc_summary[, gene_order := NULL]
fwrite(coloc_summary, file.path(result_dir, "gate14_coloc_summary.tsv"),
       sep = "\t", na = "NA")

if (length(harmonized_rows)) {
  harmonized <- rbindlist(harmonized_rows, fill = TRUE)
} else {
  harmonized <- data.table()
}
fwrite(harmonized,
       file.path(result_dir, "gate14_coloc_harmonized_regions.tsv.gz"),
       sep = "\t", compress = "gzip", na = "NA")

# G14_F01: published Xu et al. 2025 forest-with-effect-table grammar.
forest <- merge(wald, annotation[, .(gene_symbol, gene_order)], by = "gene_symbol")
setorder(forest, gene_order)
forest[, y := .N:1L]
forest[, row_fill := ifelse(seq_len(.N) %% 2L == 0L,
                            pcol[["XU2025_forest_band"]],
                            pcol[["XU2025_canvas"]])]
forest[, `:=`(
  display_gene = paste0(gene_symbol, "  [", frozen_family, "]"),
  display_or = sprintf("%.2f (%.2f–%.2f)", OR, CI_low, CI_high),
  display_p = format.pval(p_wald, digits = 3, eps = 1e-300),
  display_bh = format.pval(BH_27_evaluable, digits = 3, eps = 1e-300),
  beta_low = log(CI_low), beta_high = log(CI_high)
)]

table_long <- rbindlist(list(
  forest[, .(y, row_fill, x = 0.02, label = display_gene, hjust = 0)],
  forest[, .(y, row_fill, x = 1.65, label = display_or, hjust = 0.5)],
  forest[, .(y, row_fill, x = 2.75, label = display_p, hjust = 0.5)],
  forest[, .(y, row_fill, x = 3.55, label = display_bh, hjust = 0.5)]
))
table_plot <- ggplot() +
  geom_rect(data = forest, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5,
                                ymax = y + 0.5, fill = row_fill),
            color = NA) +
  scale_fill_identity() +
  geom_text(data = table_long,
            aes(x = x, y = y, label = label, hjust = hjust), size = 3.1,
            color = pcol[["XU2025_text"]]) +
  annotate("text", x = 0.02, y = nrow(forest) + 0.9, label = "Gene [frozen family]",
           hjust = 0, fontface = "bold", size = 3.2) +
  annotate("text", x = 1.65, y = nrow(forest) + 0.9, label = "OR (95% CI)",
           fontface = "bold", size = 3.2) +
  annotate("text", x = 2.75, y = nrow(forest) + 0.9, label = "P",
           fontface = "bold", size = 3.2) +
  annotate("text", x = 3.55, y = nrow(forest) + 0.9, label = "BH-FDR",
           fontface = "bold", size = 3.2) +
  coord_cartesian(xlim = c(0, 4.0), ylim = c(0.5, nrow(forest) + 1.4),
                  clip = "off") +
  theme_void() +
  theme(plot.margin = margin(8, 0, 25, 8))

x_range <- range(c(forest$beta_low, forest$beta_high), finite = TRUE)
x_pad <- max(0.2, diff(x_range) * 0.05)
forest_plot <- ggplot(forest, aes(y = y)) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5,
                fill = row_fill), color = NA) +
  scale_fill_identity() +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45,
             color = pcol[["XU2025_text"]]) +
  geom_errorbar(aes(xmin = beta_low, xmax = beta_high), orientation = "y",
                width = 0, linewidth = 0.65,
                color = pcol[["XU2025_forest_blue"]]) +
  geom_point(aes(x = beta_wald), shape = 15, size = 2.3,
             color = pcol[["XU2025_forest_blue"]]) +
  scale_x_continuous(
    limits = c(x_range[1] - x_pad, x_range[2] + x_pad),
    labels = function(x) format(exp(x), digits = 2),
    name = "Odds ratio (log scale)"
  ) +
  scale_y_continuous(limits = c(0.5, nrow(forest) + 1.4), breaks = NULL) +
  theme_classic(base_size = 9) +
  theme(
    axis.line.y = element_blank(), axis.title.y = element_blank(),
    axis.ticks.y = element_blank(), plot.margin = margin(8, 8, 25, 0),
    panel.background = element_rect(fill = pcol[["XU2025_canvas"]], color = NA),
    plot.background = element_rect(fill = pcol[["XU2025_canvas"]], color = NA)
  )

forest_grob <- arrangeGrob(table_plot, forest_plot, ncol = 2, widths = c(1.55, 1))
ggsave(file.path(figure_dir, "G14_F01_MR_forest.pdf"), forest_grob,
       width = 12, height = 7.8, device = cairo_pdf, bg = pcol[["XU2025_canvas"]])
ggsave(file.path(figure_dir, "G14_F01_MR_forest.png"), forest_grob,
       width = 12, height = 7.8, dpi = 320, device = gate14_png,
       bg = pcol[["XU2025_canvas"]])

# G14_F05: standard paired regional association scatter; one page per eligible
# gene-tissue pair, preserving the frozen published colors and layout grammar.
eligible_pairs <- coloc_summary[n_overlap >= 100L & coloc_status %chin% c("COLOC_PASS", "COLOC_FAIL")]
regional_pdf <- file.path(figure_dir, "G14_F05_coloc_regional_scatter.pdf")
regional_png_dir <- file.path(figure_dir, "G14_F05_panels")
dir.create(regional_png_dir, recursive = TRUE, showWarnings = FALSE)

make_regional_plot <- function(pair, dat) {
  q_lead <- dat[which.min(qtl_p), snp_key]
  y_lead <- dat[which.min(outcome_p), snp_key]
  qdat <- dat[, .(
    position, snp_key, trait = "Exposure cis-eQTL",
    neglog10p = -log10(pmax(qtl_p, 1e-300)),
    highlight = snp_key == q_lead,
    highlight_color = pcol[["XU2025_scatter_blue"]]
  )]
  ydat <- dat[, .(
    position, snp_key, trait = "FinnGen chondrosarcoma",
    neglog10p = -log10(pmax(outcome_p, 1e-300)),
    highlight = snp_key == y_lead,
    highlight_color = pcol[["XU2025_scatter_green"]]
  )]
  plot_dat <- rbind(qdat, ydat)
  plot_dat[, trait := factor(trait,
    levels = c("Exposure cis-eQTL", "FinnGen chondrosarcoma"))]
  ggplot(plot_dat, aes(x = position / 1e6, y = neglog10p)) +
    geom_point(color = pcol[["XU2025_text"]], alpha = 0.42, size = 0.75) +
    geom_point(data = plot_dat[highlight == TRUE], aes(color = highlight_color),
               alpha = 1, size = 2.1) +
    scale_color_identity() +
    facet_grid(trait ~ ., scales = "free_y") +
    labs(
      title = paste0(pair$gene_symbol, " - ", pair$tissue),
      subtitle = sprintf(
        "n overlap = %d; PP.H4 = %.3f; H4/(H3+H4) = %.3f; %s",
        pair$n_overlap, pair$PP.H4, pair$H4_over_H3_H4, pair$coloc_status
      ),
      x = paste0("Chromosome ", dat$chromosome[[1]], " position (Mb)"),
      y = expression(-log[10](italic(P)))
    ) +
    theme_gray(base_size = 10) +
    theme(
      panel.background = element_rect(fill = pcol[["XU2025_scatter_canvas"]], color = NA),
      plot.background = element_rect(fill = pcol[["XU2025_canvas"]], color = NA),
      strip.background = element_rect(fill = pcol[["XU2025_forest_band"]], color = NA),
      strip.text = element_text(color = pcol[["XU2025_text"]], face = "bold"),
      plot.title = element_text(face = "bold")
    )
}

if (nrow(eligible_pairs)) {
  cairo_pdf(regional_pdf, width = 8.2, height = 6.4, onefile = TRUE)
  for (i in seq_len(nrow(eligible_pairs))) {
    pair <- eligible_pairs[i]
    dat <- harmonized[gene_symbol == pair$gene_symbol & tissue == pair$tissue]
    p <- make_regional_plot(pair, dat)
    print(p)
    png_name <- paste0("G14_F05_", pair$gene_symbol, "_", pair$tissue, ".png")
    ggsave(file.path(regional_png_dir, png_name), p, width = 8.2,
           height = 6.4, dpi = 260, device = gate14_png,
           bg = pcol[["XU2025_canvas"]])
  }
  dev.off()
}

figure_status <- data.table(
  figure_id = c("G14_F01", "G14_F02", "G14_F03", "G14_F04", "G14_F05"),
  status = c(
    "GENERATED",
    "NOT_GENERATED_BY_CONTRACT",
    "NOT_GENERATED_BY_CONTRACT",
    "NOT_GENERATED_BY_CONTRACT",
    if (nrow(eligible_pairs)) "GENERATED" else "NOT_GENERATED_BY_CONTRACT"
  ),
  n_panels_or_rows = c(nrow(forest), 0L, 0L, 0L, nrow(eligible_pairs)),
  reason = c(
    "All evaluable frozen genes shown; no significance filtering",
    "No exposure has at least 3 independent instruments",
    "No exposure has at least 3 independent instruments",
    "No exposure has at least 3 independent instruments",
    if (nrow(eligible_pairs))
      "Only gene-tissue pairs with >=100 untruncated harmonized regional SNPs"
    else "No gene-tissue pair met the frozen >=100-overlap rule"
  ),
  published_prototype = c(
    "Xu et al. 2025 Fig.2/Fig.5",
    "Xu et al. 2025 Fig.3-4/Fig.6",
    "Xu et al. 2025 Supplementary funnel figures",
    "Xu et al. 2025 Supplementary leave-one-out figures",
    "eQTL Catalogue API v2 tutorial standard paired regional association scatter"
  )
)
fwrite(figure_status, file.path(result_dir, "gate14_figure_status.tsv"),
       sep = "\t", na = "NA")

cat("\nGate 14 coloc complete\n")
cat("Pairs:", nrow(coloc_summary), "\n")
cat("Evaluable coloc pairs:", sum(coloc_summary$n_overlap >= 100L, na.rm = TRUE), "\n")
cat("Coloc passes:", sum(coloc_summary$causal_upgrade_coloc_pass, na.rm = TRUE), "\n")
cat("Regional figure panels:", nrow(eligible_pairs), "\n")
