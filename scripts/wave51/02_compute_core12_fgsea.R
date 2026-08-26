#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

script_arg <- commandArgs(trailingOnly = FALSE)[grep("--file=", commandArgs(trailingOnly = FALSE))][1]
script_path <- sub("^--file=", "", script_arg)
root <- normalizePath(file.path(dirname(script_path), "..", ".."))
if (!dir.exists(root)) {
  root <- normalizePath(".")
}

de <- fread(file.path(root, "results/gate22/gate22_all_contrast_limma.tsv.gz"))
core_long <- fread(file.path(root, "results/gate22/gate22_core12_gene_logfc.tsv"))
contrast_order <- c(
  "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
  "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353"
)
core12 <- sort(unique(core_long$gene_symbol))
set.seed(51022026)

rows <- lapply(contrast_order, function(cid) {
  dd <- de[contrast_id == cid & is.finite(moderated_t)]
  ranks <- setNames(dd$moderated_t, dd$gene_symbol)
  ranks <- sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)
  measured <- intersect(core12, names(ranks))
  fg <- fgseaMultilevel(
    pathways = list(Core12 = measured),
    stats = ranks,
    minSize = 10,
    maxSize = 20,
    eps = 0
  )
  data.table(
    contrast_id = cid,
    frozen_core_n = length(core12),
    measured_core_n = length(measured),
    ES = fg$ES,
    NES = fg$NES,
    nominal_p = fg$pval,
    leading_edge = paste(fg$leadingEdge[[1]], collapse = ";")
  )
})

result <- rbindlist(rows)
result[, global_BH := p.adjust(nominal_p, method = "BH")]
result[, seed := 51022026L]
out <- file.path(root, "results/wave51_figure5/Figure_5E_Core12_fgsea_summary.tsv")
fwrite(result, out, sep = "\t")
cat(out, "\n")
