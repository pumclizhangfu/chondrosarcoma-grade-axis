#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(fgsea)
  library(ggplot2)
  library(pheatmap)
  library(igraph)
})

set.seed(20260820)
root <- normalizePath(getwd())
stopifnot(basename(root) == "chondrosarcoma_grade_ecosystem_project")
res_dir <- file.path(root, "results/gate13")
fig_dir <- file.path(root, "figures/gate13")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, open = "wt") else file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

pal <- read.delim(file.path(root, "config/gate8_published_palette.tsv"), check.names = FALSE)
pcol <- setNames(pal$hex, pal$palette_id)
core12 <- c("ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1",
            "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A")

# -----------------------------------------------------------------------------
# Frozen E-MTAB-7264 disease-grade signature
# -----------------------------------------------------------------------------
disease_path <- file.path(root, "results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz")
map_path <- file.path(root, "results/gate4/emtab7264_G2_G3_development_sample_map.tsv")
d0 <- read.delim(gzfile(disease_path), check.names = FALSE)
stopifnot(d0[[1]][1] == "A1BG")
disease_expr <- as.matrix(d0[, -1, drop = FALSE])
storage.mode(disease_expr) <- "double"
rownames(disease_expr) <- d0[[1]]
sm <- read.delim(map_path, check.names = FALSE)
stopifnot(sum(sm$grade_binary == "G2") == 39L, sum(sm$grade_binary == "G3") == 17L)
stopifnot(setequal(colnames(disease_expr), sm$sample_id))
sm <- sm[match(colnames(disease_expr), sm$sample_id), ]
sm$center <- factor(sm$center)
sm$grade_binary <- factor(sm$grade_binary, levels = c("G2", "G3"))

design_main <- model.matrix(~ center + grade_binary, data = sm)
stopifnot(qr(design_main)$rank == ncol(design_main))
fit_main <- eBayes(lmFit(disease_expr, design_main), trend = TRUE, robust = TRUE)
coef_main <- grep("^grade_binaryG3$", colnames(design_main))
stopifnot(length(coef_main) == 1L)
disease_de <- topTable(fit_main, coef = coef_main, number = Inf, sort.by = "none")
disease_de$gene_symbol <- rownames(disease_de)
disease_de <- disease_de[, c("gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
disease_de$primary_deg <- disease_de$adj.P.Val < 0.05 & abs(disease_de$logFC) >= 0.25
disease_de$direction <- ifelse(disease_de$logFC > 0, "G3_up", "G3_down")
disease_de <- disease_de[order(-abs(disease_de$t), disease_de$gene_symbol), ]
write_tsv(disease_de, file.path(res_dir, "gate13_disease_grade_limma.tsv"))

design_sens <- model.matrix(~ grade_binary, data = sm)
fit_sens <- eBayes(lmFit(disease_expr, design_sens), trend = TRUE, robust = TRUE)
disease_sens <- topTable(fit_sens, coef = "grade_binaryG3", number = Inf, sort.by = "none")
disease_sens$gene_symbol <- rownames(disease_sens)
disease_sens$primary_deg <- disease_sens$adj.P.Val < 0.05 & abs(disease_sens$logFC) >= 0.25
disease_sens <- disease_sens[, c("gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "primary_deg")]
write_tsv(disease_sens, file.path(res_dir, "gate13_disease_grade_limma_grade_only_sensitivity.tsv"))

up_tab <- disease_de[disease_de$primary_deg & disease_de$logFC > 0, ]
down_tab <- disease_de[disease_de$primary_deg & disease_de$logFC < 0, ]
up_tab <- up_tab[order(-abs(up_tab$t), up_tab$gene_symbol), ]
down_tab <- down_tab[order(-abs(down_tab$t), down_tab$gene_symbol), ]
disease_up <- head(up_tab$gene_symbol, 150)
disease_down <- head(down_tab$gene_symbol, 150)
query_evaluable <- length(disease_up) >= 25L && length(disease_down) >= 25L
query_tab <- rbind(
  data.frame(gene_symbol = disease_up, query_arm = "G3_up", rank_in_arm = seq_along(disease_up)),
  data.frame(gene_symbol = disease_down, query_arm = "G3_down", rank_in_arm = seq_along(disease_down))
)
write_tsv(query_tab, file.path(res_dir, "gate13_frozen_disease_query.tsv"))
query_summary <- data.frame(
  metric = c("G2_n", "G3_n", "center_adjusted_design_rank", "center_adjusted_design_columns",
             "significant_G3_up", "significant_G3_down", "query_G3_up", "query_G3_down", "query_evaluable"),
  value = c(39, 17, qr(design_main)$rank, ncol(design_main), nrow(up_tab), nrow(down_tab),
            length(disease_up), length(disease_down), query_evaluable)
)
write_tsv(query_summary, file.path(res_dir, "gate13_disease_query_summary.tsv"))

# -----------------------------------------------------------------------------
# GSE96760 exact RNA-seq perturbations
# -----------------------------------------------------------------------------
contrast_lock <- read.delim(file.path(root, "config/gate13_sample_contrast_lock.tsv"), check.names = FALSE)
rna_lock <- contrast_lock[contrast_lock$dataset == "GSE96760", ]
sample_ids <- unique(unlist(strsplit(paste(c(rna_lock$treatment_samples, rna_lock$control_samples), collapse = ";"), ";", fixed = TRUE)))
count_dir <- file.path(root, "data/external/gse96760/locked_samples")
all_files <- list.files(count_dir, pattern = "_counts[.]txt[.]gz$", full.names = TRUE)
file_gsm <- sub("_.*$", "", basename(all_files))
stopifnot(setequal(sample_ids, file_gsm), length(sample_ids) == 20L)
all_files <- all_files[match(sample_ids, file_gsm)]

read_count <- function(path) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  stopifnot(identical(colnames(x), c("GeneID", "Counts")))
  x
}
cl <- lapply(all_files, read_count)
ref_ids <- as.character(cl[[1]]$GeneID)
stopifnot(all(vapply(cl, function(x) identical(as.character(x$GeneID), ref_ids), logical(1))))
counts_entrez <- do.call(cbind, lapply(cl, function(x) x$Counts))
rownames(counts_entrez) <- ref_ids
colnames(counts_entrez) <- sample_ids
symbols <- mapIds(org.Hs.eg.db, keys = ref_ids, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
keep_map <- !is.na(symbols) & nzchar(symbols)
counts_symbol <- rowsum(counts_entrez[keep_map, , drop = FALSE], group = unname(symbols[keep_map]), reorder = TRUE)
storage.mode(counts_symbol) <- "integer"

dge <- DGEList(counts = counts_symbol)
keep_expr <- rowSums(cpm(dge) >= 1) >= 2L
dge <- dge[keep_expr, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")

sample_group <- setNames(rep(NA_character_, length(sample_ids)), sample_ids)
for (i in seq_len(nrow(rna_lock))) {
  tx <- strsplit(rna_lock$treatment_samples[i], ";", fixed = TRUE)[[1]]
  ct <- strsplit(rna_lock$control_samples[i], ";", fixed = TRUE)[[1]]
  sample_group[tx] <- paste0("TX_", rna_lock$contrast_id[i])
  ctrl_name <- paste0("CTRL_", rna_lock$candidate[i], "_", rna_lock$time_h[i], "H")
  sample_group[ct] <- ctrl_name
}
stopifnot(!anyNA(sample_group))
sample_group <- factor(unname(sample_group), levels = unique(unname(sample_group)))
rna_design <- model.matrix(~ 0 + sample_group)
colnames(rna_design) <- make.names(levels(sample_group))
rownames(rna_design) <- sample_ids

v <- voom(dge, rna_design, plot = FALSE)
contrast_strings <- character(nrow(rna_lock))
for (i in seq_len(nrow(rna_lock))) {
  tx_name <- make.names(paste0("TX_", rna_lock$contrast_id[i]))
  ct_name <- make.names(paste0("CTRL_", rna_lock$candidate[i], "_", rna_lock$time_h[i], "H"))
  contrast_strings[i] <- paste0(tx_name, "-", ct_name)
}
names(contrast_strings) <- rna_lock$contrast_id
cmat <- makeContrasts(contrasts = contrast_strings, levels = rna_design)
fit_rna <- eBayes(contrasts.fit(lmFit(v, rna_design), cmat), trend = TRUE, robust = TRUE)

rna_de_list <- lapply(seq_len(nrow(rna_lock)), function(i) {
  z <- topTable(fit_rna, coef = i, number = Inf, sort.by = "none")
  z$gene_symbol <- rownames(z)
  z$contrast_id <- rna_lock$contrast_id[i]
  z$candidate <- rna_lock$candidate[i]
  z$dataset <- "GSE96760"
  z$drug_deg <- z$adj.P.Val < 0.05 & abs(z$logFC) >= 0.25
  z[, c("contrast_id", "candidate", "dataset", "gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "drug_deg")]
})

rna_logcpm <- cpm(dge, log = TRUE, prior.count = 2)
rna_qc <- lapply(seq_len(nrow(rna_lock)), function(i) {
  tx <- strsplit(rna_lock$treatment_samples[i], ";", fixed = TRUE)[[1]]
  ct <- strsplit(rna_lock$control_samples[i], ";", fixed = TRUE)[[1]]
  tx_cor <- cor(rna_logcpm[, tx[1]], rna_logcpm[, tx[2]], method = "pearson")
  ct_cor <- cor(rna_logcpm[, ct[1]], rna_logcpm[, ct[2]], method = "pearson")
  data.frame(contrast_id = rna_lock$contrast_id[i], candidate = rna_lock$candidate[i], dataset = "GSE96760",
             treatment_replicate_cor = tx_cor, control_replicate_cor = ct_cor,
             minimum_replicate_cor = min(tx_cor, ct_cor), qc_evaluable = min(tx_cor, ct_cor) >= 0.90)
})

# -----------------------------------------------------------------------------
# GSE13477 released processed microarray perturbation
# -----------------------------------------------------------------------------
read_series_matrix <- function(path) {
  ln <- readLines(gzfile(path), warn = FALSE)
  b <- grep("^!series_matrix_table_begin", ln)
  e <- grep("^!series_matrix_table_end", ln)
  stopifnot(length(b) == 1L, length(e) == 1L, e > b + 1L)
  read.delim(text = paste(ln[(b + 1L):(e - 1L)], collapse = "\n"), check.names = FALSE, quote = "\"")
}

read_gpl <- function(path) {
  ln <- readLines(gzfile(path), warn = FALSE)
  b <- grep("^!platform_table_begin", ln)
  e <- grep("^!platform_table_end", ln)
  stopifnot(length(b) == 1L, length(e) == 1L, e > b + 1L)
  read.delim(text = paste(ln[(b + 1L):(e - 1L)], collapse = "\n"), check.names = FALSE, quote = "\"")
}

gse13477 <- read_series_matrix(file.path(root, "data/external/gse13477/GSE13477_series_matrix.txt.gz"))
gpl570 <- read_gpl(file.path(root, "data/external/gse13477/GPL570.annot.gz"))
colnames(gse13477)[1] <- "ID"
stopifnot(all(c("ID", "Gene symbol") %in% colnames(gpl570)))
ann <- gpl570[, c("ID", "Gene symbol")]
ann <- ann[!is.na(ann$`Gene symbol`) & nzchar(ann$`Gene symbol`) & ann$`Gene symbol` != "---" &
             !grepl("///", ann$`Gene symbol`, fixed = TRUE), ]
idx <- match(gse13477$ID, ann$ID)
keep_probe <- !is.na(idx)
expr_probe <- as.matrix(gse13477[keep_probe, -1, drop = FALSE])
storage.mode(expr_probe) <- "double"
expr_probe <- log2(expr_probe + 1)
expr_probe <- normalizeBetweenArrays(expr_probe, method = "quantile")
probe_symbol <- trimws(ann$`Gene symbol`[idx[keep_probe]])
split_idx <- split(seq_along(probe_symbol), probe_symbol)
expr_gene <- t(vapply(split_idx, function(ii) apply(expr_probe[ii, , drop = FALSE], 2, median), numeric(ncol(expr_probe))))

sang_samples <- c("GSM339721", "GSM339722", "GSM339725", "GSM339726")
stopifnot(all(sang_samples %in% colnames(expr_gene)))
sang_expr <- expr_gene[, sang_samples, drop = FALSE]
sang_group <- factor(c("Control", "Control", "Sangivamycin", "Sangivamycin"), levels = c("Control", "Sangivamycin"))
sang_design <- model.matrix(~ 0 + sang_group)
colnames(sang_design) <- levels(sang_group)
sang_fit <- eBayes(contrasts.fit(lmFit(sang_expr, sang_design), makeContrasts(Sangivamycin-Control, levels = sang_design)),
                   trend = TRUE, robust = TRUE)
sang_de <- topTable(sang_fit, number = Inf, sort.by = "none")
sang_de$gene_symbol <- rownames(sang_de)
sang_de$contrast_id <- "SANGIVAMYCIN_2_24H"
sang_de$candidate <- "Sangivamycin"
sang_de$dataset <- "GSE13477"
sang_de$drug_deg <- sang_de$adj.P.Val < 0.05 & abs(sang_de$logFC) >= 0.25
sang_de <- sang_de[, c("contrast_id", "candidate", "dataset", "gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "drug_deg")]
sang_tx_cor <- cor(sang_expr[, "GSM339725"], sang_expr[, "GSM339726"])
sang_ct_cor <- cor(sang_expr[, "GSM339721"], sang_expr[, "GSM339722"])
sang_qc <- data.frame(contrast_id = "SANGIVAMYCIN_2_24H", candidate = "Sangivamycin", dataset = "GSE13477",
                      treatment_replicate_cor = sang_tx_cor, control_replicate_cor = sang_ct_cor,
                      minimum_replicate_cor = min(sang_tx_cor, sang_ct_cor),
                      qc_evaluable = min(sang_tx_cor, sang_ct_cor) >= 0.90)

de_list <- c(rna_de_list, list(sang_de))
all_de <- do.call(rbind, de_list)
all_qc <- rbind(do.call(rbind, rna_qc), sang_qc)
write_tsv(all_de, file.path(res_dir, "gate13_all_drug_contrast_limma.tsv.gz"))
write_tsv(all_qc, file.path(res_dir, "gate13_replicate_qc.tsv"))

# -----------------------------------------------------------------------------
# Frozen bidirectional rank reversal and core-12 effects
# -----------------------------------------------------------------------------
gsea_rows <- list()
query_coverage <- do.call(rbind, lapply(de_list, function(d) {
  genes <- unique(d$gene_symbol)
  nu <- sum(disease_up %in% genes)
  nd <- sum(disease_down %in% genes)
  data.frame(contrast_id = unique(d$contrast_id), candidate = unique(d$candidate), dataset = unique(d$dataset),
             measured_G3_up = nu, frozen_G3_up = length(disease_up), coverage_G3_up = nu / length(disease_up),
             measured_G3_down = nd, frozen_G3_down = length(disease_down), coverage_G3_down = nd / length(disease_down),
             coverage_evaluable = nu >= 20L && nu / length(disease_up) >= 0.80 &&
               nd >= 20L && nd / length(disease_down) >= 0.80)
}))
write_tsv(query_coverage, file.path(res_dir, "gate13_query_coverage_by_contrast.tsv"))
if (query_evaluable) {
  for (i in seq_along(de_list)) {
    d <- de_list[[i]]
    d <- d[is.finite(d$t) & !is.na(d$gene_symbol), ]
    d <- d[order(d$t, decreasing = TRUE), ]
    ranks <- d$t
    names(ranks) <- d$gene_symbol
    ranks <- ranks[!duplicated(names(ranks))]
    measured_up <- sum(disease_up %in% names(ranks))
    measured_down <- sum(disease_down %in% names(ranks))
    arm_paths <- list()
    if (measured_up >= 20L && measured_up / length(disease_up) >= 0.80) arm_paths$G3_up <- disease_up
    if (measured_down >= 20L && measured_down / length(disease_down) >= 0.80) arm_paths$G3_down <- disease_down
    if (!length(arm_paths)) next
    fg <- suppressWarnings(fgseaMultilevel(pathways = arm_paths,
                                           stats = ranks, minSize = 20, maxSize = 150,
                                           eps = 0, nPermSimple = 10000))
    fg <- as.data.frame(fg)
    fg$contrast_id <- unique(d$contrast_id)
    fg$candidate <- unique(d$candidate)
    fg$dataset <- unique(d$dataset)
    gsea_rows[[length(gsea_rows) + 1L]] <- fg[, c("contrast_id", "candidate", "dataset", "pathway", "size", "ES", "NES", "pval", "padj")]
  }
}
gsea <- if (length(gsea_rows)) do.call(rbind, gsea_rows) else data.frame()
if (nrow(gsea)) {
  gsea$global_BH <- p.adjust(gsea$pval, method = "BH")
  gsea$expected_reversal <- ifelse(gsea$pathway == "G3_up", gsea$NES < 0, gsea$NES > 0)
}
write_tsv(gsea, file.path(res_dir, "gate13_bidirectional_fgsea.tsv"))

contrast_summary <- data.frame()
if (nrow(gsea)) {
  contrast_summary_list <- lapply(unique(gsea$contrast_id), function(cid) {
    z <- gsea[gsea$contrast_id == cid, ]
    zu <- z[z$pathway == "G3_up", ]
    zd <- z[z$pathway == "G3_down", ]
    if (nrow(zu) != 1L || nrow(zd) != 1L) return(NULL)
    qc <- all_qc[all_qc$contrast_id == cid, ]
    stopifnot(nrow(zu) == 1L, nrow(zd) == 1L, nrow(qc) == 1L)
    pass <- qc$qc_evaluable && zu$NES < 0 && zd$NES > 0 && zu$pval < 0.05 && zd$pval < 0.05 &&
      zu$global_BH < 0.10 && zd$global_BH < 0.10
    concordant_conflict <- qc$qc_evaluable && zu$NES > 0 && zd$NES < 0 &&
      zu$global_BH < 0.10 && zd$global_BH < 0.10
    data.frame(contrast_id = cid, candidate = zu$candidate, dataset = zu$dataset,
               NES_G3_up = zu$NES, P_G3_up = zu$pval, BH_G3_up = zu$global_BH,
               NES_G3_down = zd$NES, P_G3_down = zd$pval, BH_G3_down = zd$global_BH,
               reversal_score = (-zu$NES + zd$NES) / 2,
               qc_evaluable = qc$qc_evaluable, primary_reversal_pass = pass,
               significant_concordant_conflict = concordant_conflict)
  })
  contrast_summary <- do.call(rbind, Filter(Negate(is.null), contrast_summary_list))
}
write_tsv(contrast_summary, file.path(res_dir, "gate13_reversal_contrast_summary.tsv"))

candidate_summary <- do.call(rbind, lapply(unique(contrast_lock$candidate), function(drug) {
  z <- contrast_summary[contrast_summary$candidate == drug & contrast_summary$qc_evaluable, ]
  n_pass <- sum(z$primary_reversal_pass)
  conflict <- any(z$significant_concordant_conflict)
  status <- if (!nrow(z)) "NOT_EVALUABLE_QUERY_COVERAGE" else if (n_pass >= 2L) "STRONG_RECURRENCE" else if (n_pass == 1L && !conflict) "SUPPORTED" else "NOT_SUPPORTED"
  data.frame(candidate = drug, evaluable_conditions = nrow(z), passing_conditions = n_pass,
             concordant_conflict = conflict, reversal_status = status,
             median_reversal_score = if (nrow(z)) median(z$reversal_score) else NA_real_)
}))
write_tsv(candidate_summary, file.path(res_dir, "gate13_candidate_reversal_summary.tsv"))

core_rows <- do.call(rbind, lapply(de_list, function(d) {
  z <- d[match(core12, d$gene_symbol), ]
  measured <- !is.na(z$gene_symbol)
  vals <- z$logFC[measured]
  p <- if (length(vals) >= 8L) suppressWarnings(wilcox.test(vals, mu = 0, alternative = "two.sided", exact = FALSE)$p.value) else NA_real_
  data.frame(contrast_id = unique(d$contrast_id), candidate = unique(d$candidate), dataset = unique(d$dataset),
             measured_core = sum(measured), negative_core = sum(vals < 0), median_core_logFC = median(vals), wilcox_P = p)
}))
core_rows$wilcox_BH <- p.adjust(core_rows$wilcox_P, method = "BH")
core_rows$core_reversal_pass <- core_rows$measured_core == 12L & core_rows$negative_core >= 8L & core_rows$wilcox_BH < 0.10
write_tsv(core_rows, file.path(res_dir, "gate13_core12_reversal.tsv"))

core_long <- do.call(rbind, lapply(de_list, function(d) {
  z <- d[match(core12, d$gene_symbol), ]
  data.frame(contrast_id = unique(d$contrast_id), candidate = unique(d$candidate), dataset = unique(d$dataset),
             gene_symbol = core12, logFC = z$logFC, P.Value = z$P.Value, adj.P.Val = z$adj.P.Val)
}))
write_tsv(core_long, file.path(res_dir, "gate13_core12_effects_long.tsv"))

# DEG overlap companion table for Xu Fig.8A-style Venn panels.
disease_set <- disease_de$gene_symbol[disease_de$primary_deg]
venn_rows <- do.call(rbind, lapply(de_list, function(d) {
  drug_set <- d$gene_symbol[d$drug_deg]
  ov <- intersect(disease_set, drug_set)
  dd <- disease_de[match(ov, disease_de$gene_symbol), c("gene_symbol", "logFC")]
  pd <- d[match(ov, d$gene_symbol), c("gene_symbol", "logFC")]
  opp <- sum(dd$logFC * pd$logFC < 0, na.rm = TRUE)
  same <- sum(dd$logFC * pd$logFC > 0, na.rm = TRUE)
  data.frame(contrast_id = unique(d$contrast_id), candidate = unique(d$candidate), dataset = unique(d$dataset),
             disease_DEGs = length(disease_set), drug_DEGs = length(drug_set), overlap = length(ov),
             overlap_opposite = opp, overlap_same = same,
             opposite_fraction = if (length(ov)) opp / length(ov) else NA_real_)
}))
venn_rows <- merge(venn_rows, all_qc[, c("contrast_id", "qc_evaluable")], by = "contrast_id", all.x = TRUE, sort = FALSE)
write_tsv(venn_rows, file.path(res_dir, "gate13_deg_overlap_summary.tsv"))

overlap_genes <- do.call(rbind, lapply(de_list, function(d) {
  ov <- intersect(disease_set, d$gene_symbol[d$drug_deg])
  if (!length(ov)) return(NULL)
  dd <- disease_de[match(ov, disease_de$gene_symbol), ]
  pd <- d[match(ov, d$gene_symbol), ]
  data.frame(contrast_id = unique(d$contrast_id), candidate = unique(d$candidate), gene_symbol = ov,
             disease_logFC = dd$logFC, drug_logFC = pd$logFC,
             directional_relation = ifelse(dd$logFC * pd$logFC < 0, "opposite", "same"))
}))
write_tsv(overlap_genes, file.path(res_dir, "gate13_deg_overlap_genes.tsv"))

# -----------------------------------------------------------------------------
# Exact L1000 metadata coverage and CTD direct-interaction replay
# -----------------------------------------------------------------------------
read_meta <- function(path) read.delim(gzfile(path), check.names = FALSE)
pert1 <- read_meta(file.path(root, "data/external/lincs_metadata/GSE92742_Broad_LINCS_pert_info.txt.gz"))
sig1 <- read_meta(file.path(root, "data/external/lincs_metadata/GSE92742_Broad_LINCS_sig_info.txt.gz"))
pert2 <- read_meta(file.path(root, "data/external/lincs_metadata/GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz"))
sig2 <- read_meta(file.path(root, "data/external/lincs_metadata/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz"))

candidate_keys <- data.frame(candidate = c("Sepantronium bromide", "Foretinib", "Sangivamycin"),
                             key = c("OTSOOHRUMBRSHZ", "CXQHYVUVSFXTMY", NA_character_),
                             name_regex = c("^(YM-155|YM155|sepantronium( bromide)?)$", "^foretinib$", "^sangivamycin$"))
l1000_rows <- list()
for (phase in c("Phase_I", "Phase_II")) {
  pp <- if (phase == "Phase_I") pert1 else pert2
  ss <- if (phase == "Phase_I") sig1 else sig2
  for (i in seq_len(nrow(candidate_keys))) {
    key <- candidate_keys$key[i]
    key_col <- intersect(c("inchi_key_prefix", "inchi_key"), colnames(pp))[1]
    key_hit <- if (!is.na(key) && !is.na(key_col)) startsWith(as.character(pp[[key_col]]), key) else rep(FALSE, nrow(pp))
    name_hit <- grepl(candidate_keys$name_regex[i], pp$pert_iname, ignore.case = TRUE)
    hit <- pp[key_hit | name_hit, , drop = FALSE]
    ids <- unique(hit$pert_id)
    sig_hit <- ss[ss$pert_id %in% ids, , drop = FALSE]
    l1000_rows[[length(l1000_rows) + 1L]] <- data.frame(
      phase = phase, candidate = candidate_keys$candidate[i], matched_pert_ids = paste(sort(ids), collapse = ";"),
      n_pert_ids = length(ids), n_signatures = nrow(sig_hit),
      n_cell_lines = if ("cell_id" %in% colnames(sig_hit)) length(unique(sig_hit$cell_id)) else NA_integer_,
      has_6h = if ("pert_time" %in% colnames(sig_hit)) any(grepl("^6", as.character(sig_hit$pert_time))) else NA,
      has_24h = if ("pert_time" %in% colnames(sig_hit)) any(grepl("^24", as.character(sig_hit$pert_time))) else NA,
      vector_status = if (nrow(sig_hit)) "METADATA_ONLY_VECTOR_NOT_DOWNLOADED" else "NOT_FOUND")
  }
}
l1000_summary <- do.call(rbind, l1000_rows)
write_tsv(l1000_summary, file.path(res_dir, "gate13_l1000_exact_metadata_coverage.tsv"))

syn <- read.delim(file.path(root, "config/gate13_candidate_synonym_lock.tsv"), check.names = FALSE)
all_synonyms <- unique(tolower(trimws(unlist(strsplit(paste(syn$locked_synonyms, collapse = ";"), ";", fixed = TRUE)))))
ctd_path <- file.path(root, "data/external/ctd/CTD_chem_gene_ixns.tsv.gz")
ctd_con <- gzfile(ctd_path, open = "rt")
ctd_kept <- character()
ctd_field_line <- character()
repeat {
  chunk <- readLines(ctd_con, n = 100000L, warn = FALSE)
  if (!length(chunk)) break
  if (!length(ctd_field_line)) ctd_field_line <- chunk[grepl("^# Fields:", chunk)]
  data_chunk <- chunk[!startsWith(chunk, "#")]
  if (length(data_chunk)) {
    chemical <- sub("\t.*$", "", data_chunk)
    ctd_kept <- c(ctd_kept, data_chunk[tolower(chemical) %in% all_synonyms])
  }
}
close(ctd_con)
stopifnot(length(ctd_field_line) == 1L)
ctd_header <- strsplit(sub("^# Fields:\\s*", "", ctd_field_line), "\t", fixed = TRUE)[[1]]
ctd <- if (length(ctd_kept)) {
  read.delim(text = paste(c(paste(ctd_header, collapse = "\t"), ctd_kept), collapse = "\n"),
             check.names = FALSE, quote = "", comment.char = "")
} else {
  setNames(as.data.frame(matrix(nrow = 0, ncol = length(ctd_header))), ctd_header)
}
ctd_hits <- list()
ctd_sum <- list()
for (i in seq_len(nrow(syn))) {
  s <- trimws(strsplit(syn$locked_synonyms[i], ";", fixed = TRUE)[[1]])
  h <- ctd[tolower(ctd$ChemicalName) %in% tolower(s) & ctd$OrganismID == 9606 & nzchar(ctd$PubMedIDs), , drop = FALSE]
  if (nrow(h)) {
    h$candidate <- syn$display_name[i]
    ctd_hits[[length(ctd_hits) + 1L]] <- h
  }
  ctd_sum[[i]] <- data.frame(candidate = syn$display_name[i], exact_human_direct_rows = nrow(h),
                             unique_genes = if (nrow(h)) length(unique(h$GeneSymbol)) else 0L,
                             unique_pubmed_ids = if (nrow(h)) length(unique(unlist(strsplit(as.character(h$PubMedIDs), "|", fixed = TRUE)))) else 0L,
                             status = if (nrow(h)) "EVALUABLE" else "CTD_NOT_EVALUABLE_ZERO_EXACT_ROWS")
}
ctd_hit_df <- if (length(ctd_hits)) do.call(rbind, ctd_hits) else data.frame()
write_tsv(ctd_hit_df, file.path(res_dir, "gate13_ctd_exact_human_interactions.tsv"))
write_tsv(do.call(rbind, ctd_sum), file.path(res_dir, "gate13_ctd_exact_summary.tsv"))

# -----------------------------------------------------------------------------
# Frozen evidence-gene assets for later STRING/g:Profiler replay
# -----------------------------------------------------------------------------
g12 <- read.delim(file.path(root, "results/gate12/gate12_gdsc_cross_dataset_summary.tsv"), check.names = FALSE)
target_rows <- list()
for (drug in c("Sepantronium bromide", "Foretinib")) {
  z <- g12[tolower(g12$drug_name_GDSC1) == tolower(drug) | tolower(g12$drug_name_GDSC2) == tolower(drug), , drop = FALSE]
  if (!nrow(z)) next
  target_text <- unique(c(z$putative_target_GDSC1, z$putative_target_GDSC2))
  target_text <- target_text[!is.na(target_text) & nzchar(target_text)]
  tokens <- unique(trimws(unlist(strsplit(paste(target_text, collapse = ","), ",", fixed = TRUE))))
  tokens <- unique(trimws(unlist(strsplit(tokens, "/", fixed = TRUE))))
  exact_map <- suppressMessages(select(org.Hs.eg.db, keys = tokens, columns = c("SYMBOL", "GENENAME"), keytype = "SYMBOL"))
  exact_map <- exact_map[!is.na(exact_map$GENENAME), ]
  exact_tokens <- exact_map$SYMBOL
  alias_tokens <- setdiff(tokens, exact_tokens)
  alias_map <- if (length(alias_tokens)) suppressMessages(select(org.Hs.eg.db, keys = alias_tokens, columns = "SYMBOL", keytype = "ALIAS")) else data.frame()
  amap <- unique(rbind(data.frame(token = exact_map$SYMBOL, gene_symbol = exact_map$SYMBOL),
                       if (nrow(alias_map)) data.frame(token = alias_map$ALIAS, gene_symbol = alias_map$SYMBOL) else NULL))
  amap <- amap[!is.na(amap$gene_symbol) & nzchar(amap$gene_symbol), ]
  if (nrow(amap)) target_rows[[length(target_rows) + 1L]] <- data.frame(candidate = drug, source = "GDSC_GATE12", evidence_type = "released_target_annotation", amap)
}
target_df <- if (length(target_rows)) unique(do.call(rbind, target_rows)) else data.frame()
write_tsv(target_df, file.path(res_dir, "gate13_frozen_target_evidence.tsv"))

rev_genes <- unique(overlap_genes$gene_symbol[overlap_genes$directional_relation == "opposite"])
target_genes <- if (nrow(target_df)) unique(target_df$gene_symbol) else character()
eligible_genes <- sort(unique(c(rev_genes, target_genes)))
write_tsv(data.frame(gene_symbol = eligible_genes,
                     reversal_overlap = eligible_genes %in% rev_genes,
                     released_target = eligible_genes %in% target_genes),
          file.path(res_dir, "gate13_network_eligible_genes.tsv"))

# -----------------------------------------------------------------------------
# Xu et al. published-prototype figures F01-F03 and conditional F05
# -----------------------------------------------------------------------------
draw_venn <- function(device_fun, path) {
  device_fun(path, width = 13, height = 7)
  op <- par(mfrow = c(2, 4), mar = c(1, 1, 3, 1), family = "sans")
  on.exit({par(op); dev.off()}, add = TRUE)
  for (cid in contrast_lock$contrast_id) {
    z <- venn_rows[venn_rows$contrast_id == cid, ]
    plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), asp = 1)
    symbols(c(0.42, 0.58), c(0.5, 0.5), circles = c(0.29, 0.29), inches = FALSE,
            bg = c(adjustcolor(pcol[["AU2026_venn_salmon"]], 0.62), adjustcolor(pcol[["AU2026_venn_blue"]], 0.62)),
            fg = c(pcol[["AU2026_venn_salmon"]], pcol[["AU2026_venn_blue"]]), add = TRUE)
    text(0.25, 0.5, z$disease_DEGs - z$overlap, cex = 1.05)
    text(0.50, 0.5, z$overlap, cex = 1.05, font = 2)
    text(0.75, 0.5, z$drug_DEGs - z$overlap, cex = 1.05)
    text(0.5, 0.12, paste0("opposite ", z$overlap_opposite, "/", z$overlap), cex = 0.82)
    title(main = gsub("_", " ", cid), cex.main = 0.9)
  }
  plot.new()
}
draw_venn(function(path, width, height) pdf(path, width = width, height = height, useDingbats = FALSE), file.path(fig_dir, "G13_F01_DEG_Venn.pdf"))
draw_venn(function(path, width, height) png(path, width = width, height = height, units = "in", res = 320), file.path(fig_dir, "G13_F01_DEG_Venn.png"))

core_mat <- matrix(core_long$logFC, nrow = length(core12), ncol = nrow(contrast_lock),
                   dimnames = list(core12, contrast_lock$contrast_id))
lim <- max(abs(core_mat), na.rm = TRUE)
lim <- max(0.5, min(lim, 3))
breaks <- seq(-lim, lim, length.out = 101)
hm_cols <- colorRampPalette(c(pcol[["AU2026_heat_low"]], pcol[["AU2026_heat_mid"]], pcol[["AU2026_heat_high"]]))(100)
draw_heat <- function(path, raster = FALSE) {
  if (raster) png(path, width = 10, height = 6.5, units = "in", res = 320) else pdf(path, width = 10, height = 6.5, useDingbats = FALSE)
  pheatmap(core_mat, cluster_rows = FALSE, cluster_cols = FALSE, color = hm_cols, breaks = breaks,
           border_color = pcol[["AU2026_canvas"]], fontsize = 8, angle_col = 45,
           main = "Frozen proliferation-core response (drug vs control)")
  dev.off()
}
draw_heat(file.path(fig_dir, "G13_F02_core12_heatmap.pdf"), FALSE)
draw_heat(file.path(fig_dir, "G13_F02_core12_heatmap.png"), TRUE)

if (nrow(gsea)) {
  gp <- gsea
  gp$contrast_id <- factor(gp$contrast_id, levels = rev(contrast_lock$contrast_id))
  gp$pathway <- factor(gp$pathway, levels = c("G3_down", "G3_up"))
  gp$mlog10_BH <- -log10(pmax(gp$global_BH, 1e-300))
  p <- ggplot(gp, aes(x = pathway, y = contrast_id, size = mlog10_BH, color = NES)) +
    geom_point() +
    scale_color_gradientn(colors = c(pcol[["AU2026_dot_low"]], pcol[["AU2026_dot_mid"]], pcol[["AU2026_dot_high"]]),
                          values = scales::rescale(c(min(gp$NES), 0, max(gp$NES)))) +
    scale_size_continuous(range = c(2.5, 9)) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), axis.title = element_blank(),
          axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "right") +
    labs(color = "NES", size = expression(-log[10](BH)), title = "Bidirectional disease-signature enrichment")
  ggsave(file.path(fig_dir, "G13_F03_reversal_dotplot.pdf"), p, width = 5.8, height = 3.5, device = cairo_pdf)
  png(file.path(fig_dir, "G13_F03_reversal_dotplot.png"), width = 5.8, height = 3.5, units = "in", res = 320)
  print(p)
  dev.off()
}

# Circular drug-gene evidence network: published Fig.8C geometry; evidence labels remain explicit.
edge_rows <- list()
if (nrow(target_df)) {
  edge_rows[[1]] <- unique(data.frame(from = target_df$candidate, to = target_df$gene_symbol,
                                      evidence = target_df$evidence_type, source = target_df$source))
}
if (nrow(overlap_genes)) {
  ro <- unique(overlap_genes[overlap_genes$directional_relation == "opposite", c("candidate", "gene_symbol")])
  edge_rows[[length(edge_rows) + 1L]] <- data.frame(from = ro$candidate, to = ro$gene_symbol,
                                                    evidence = "opposite_DE_overlap", source = "direct_perturbation")
}
drug_gene_edges <- if (length(edge_rows)) unique(do.call(rbind, edge_rows)) else data.frame()
write_tsv(drug_gene_edges, file.path(res_dir, "gate13_drug_gene_evidence_edges.tsv"))

f05_generated <- nrow(drug_gene_edges) >= 5L && length(unique(drug_gene_edges$to)) >= 5L
if (f05_generated) {
  g <- graph_from_data_frame(drug_gene_edges[, c("from", "to")], directed = FALSE)
  deg <- degree(g)
  is_drug <- V(g)$name %in% unique(drug_gene_edges$from)
  vcols <- colorRampPalette(c(pcol[["AU2026_network_low"]], pcol[["AU2026_network_mid"]], pcol[["AU2026_network_high"]]))(100)
  di <- as.integer(cut(deg, breaks = 100, include.lowest = TRUE))
  plot_net <- function(path, raster = FALSE) {
    if (raster) png(path, width = 10, height = 10, units = "in", res = 320) else pdf(path, width = 10, height = 10, useDingbats = FALSE)
    plot(g, layout = layout_in_circle(g), vertex.color = ifelse(is_drug, pcol[["AU2026_network_high"]], vcols[di]),
         vertex.size = ifelse(is_drug, 12, 3.5 + 1.2 * log1p(deg)), vertex.label.cex = ifelse(is_drug, 0.8, 0.34),
         vertex.label.color = pcol[["AU2026_text"]], vertex.frame.color = pcol[["AU2026_canvas"]],
         edge.color = adjustcolor(pcol[["AU2026_network_edge"]], 0.32), edge.width = 0.5,
         main = "Drug-gene evidence network")
    dev.off()
  }
  plot_net(file.path(fig_dir, "G13_F05_drug_gene_network.pdf"), FALSE)
  plot_net(file.path(fig_dir, "G13_F05_drug_gene_network.png"), TRUE)
}

figure_status <- data.frame(
  figure_id = c("G13_F01", "G13_F02", "G13_F03", "G13_F04", "G13_F05", "G13_F06", "G13_F07", "G13_F08"),
  status = c("GENERATED", "GENERATED", if (nrow(gsea)) "GENERATED" else "NOT_GENERATED_BY_CONTRACT",
             "PENDING_TARGET_SOURCE_AUDIT", if (f05_generated) "GENERATED" else "NOT_GENERATED_BY_CONTRACT",
             "PENDING_STRING", "PENDING_GPROFILER", "PENDING_RELATION_SOURCE"),
  reason = c("All seven locked contrasts were retained", "Core-12 measurement contract evaluated",
             if (nrow(gsea)) "Primary disease query was evaluable" else "Primary disease query was not evaluable",
             "Requires at least three independently populated gene-level target sources",
             if (f05_generated) "At least five genes and five evidence edges" else "Fewer than five eligible genes or edges",
             "Requires official STRING replay", "Requires official g:Profiler replay",
             "Requires an official replayable coexpression/shared-domain relation source")
)
write_tsv(figure_status, file.path(res_dir, "gate13_figure_status_interim.tsv"))

sink(file.path(res_dir, "gate13_r_session_info.txt"))
sessionInfo()
sink()

cat("Gate13 perturbation stage complete\n")
cat("Disease query:", length(disease_up), "up /", length(disease_down), "down; evaluable=", query_evaluable, "\n")
print(all_qc)
print(contrast_summary)
print(candidate_summary)
print(core_rows)
print(l1000_summary)
print(do.call(rbind, ctd_sum))
