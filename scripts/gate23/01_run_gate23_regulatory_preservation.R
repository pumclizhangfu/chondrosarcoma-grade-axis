#!/usr/bin/env Rscript

.libPaths(c("/private/tmp/gate23_Rlib", .libPaths()))
suppressPackageStartupMessages({
  library(decoupleR)
  library(WGCNA)
  library(ggplot2)
  library(digest)
  library(jsonlite)
})
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(2302026)
allowWGCNAThreads(nThreads = 4)

root <- normalizePath(".", mustWork = TRUE)
res_dir <- file.path(root, "results/gate23")
fig_dir <- file.path(root, "figures/gate23")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

required <- c(
  "config/gate23_analysis_lock.tsv", "config/gate23_figure_contract.tsv",
  "config/gate23_candidate_tf_lock.tsv", "config/gate23_module_lock.tsv",
  "config/gate23_resource_lock.tsv", "config/gate23_preregistration_fingerprints.tsv",
  "reports/66_gate23_regulatory_activity_module_preservation_preregistration.md",
  "results/gate23/gate23_dorothea_human_ABC.tsv",
  "results/gate23/gate23_progeny_human_top500.tsv",
  "results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz",
  "results/gate4/emtab7264_G2_G3_development_sample_map.tsv",
  "results/gate17/gate17_external_full_gene_log2cpm.tsv.gz",
  "results/gate17/gate17_external_feature_scores.tsv",
  "results/gate21/gate21_gse303334_log2cpm_gene_matrix.tsv.gz",
  "config/gate21_sample_lock.tsv", "results/gate7/gate7_patient_malignant_log2cpm.tsv",
  "results/gate7/gate7_patient_malignant_pseudobulk_scores.tsv",
  "config/gate22_sample_lock.tsv", "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt",
  "results/gate22/gate22_GSE156565_normalized_log_expression.tsv.gz",
  "results/gate22/gate22_GSE248490_normalized_log_expression.tsv.gz",
  "results/gate22/gate22_GSE289237_normalized_log_expression.tsv.gz",
  "results/gate22/gate22_GSE261434_normalized_log_expression.tsv.gz"
)
stopifnot(all(file.exists(file.path(root, required))))
fp_lock <- read.delim(file.path(root, "config/gate23_preregistration_fingerprints.tsv"), check.names=FALSE)
fp_current <- vapply(file.path(root, fp_lock$path), digest, character(1), algo="sha256", file=TRUE)
stopifnot(all(fp_current == fp_lock$sha256))

read_matrix <- function(path) {
  x <- read.delim(path, check.names = FALSE)
  rownames(x) <- x[[1]]
  m <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  stopifnot(!anyDuplicated(rownames(m)), !anyDuplicated(colnames(m)), !anyNA(m), all(is.finite(m)))
  m
}

z_rows <- function(m) {
  mu <- rowMeans(m)
  s <- apply(m, 1, sd)
  keep <- is.finite(s) & s > 0
  z <- sweep(sweep(m[keep, , drop = FALSE], 1, mu[keep], "-"), 1, s[keep], "/")
  stopifnot(all(is.finite(z)))
  z
}

long_to_matrix <- function(x, sources, samples) {
  out <- matrix(NA_real_, nrow = length(sources), ncol = length(samples),
                dimnames = list(sources, samples))
  x <- as.data.frame(x)
  ok <- x$source %in% sources & x$condition %in% samples
  out[cbind(match(x$source[ok], sources), match(x$condition[ok], samples))] <- x$score[ok]
  out
}

candidate_lock <- read.delim(file.path(root, "config/gate23_candidate_tf_lock.tsv"), check.names = FALSE)
module_lock <- read.delim(file.path(root, "config/gate23_module_lock.tsv"), check.names = FALSE)
candidate_tfs <- candidate_lock$TF
core12 <- module_lock$gene_symbol[module_lock$module == "Core12"]
p7 <- module_lock$gene_symbol[module_lock$module == "P7_top30"]
stopifnot(length(candidate_tfs) == 14L, length(core12) == 12L, length(p7) == 30L)

dor <- read.delim(file.path(res_dir, "gate23_dorothea_human_ABC.tsv"), check.names = FALSE)
dor <- dor[dor$tf %in% candidate_tfs, c("tf", "target", "mor", "confidence")]
names(dor)[1] <- "source"
prog_raw <- read.delim(file.path(res_dir, "gate23_progeny_human_top500.tsv"), check.names = FALSE)
prog <- data.frame(source = prog_raw$variable, target = prog_raw$gene,
                   mor = prog_raw$mor * prog_raw$likelihood)
progeny_pathways <- sort(unique(prog$source))
stopifnot(length(progeny_pathways) == 14L)

gmt <- strsplit(readLines(file.path(root, "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt"), warn = FALSE), "\t", fixed = TRUE)
hallmark_all <- setNames(lapply(gmt, function(x) x[-c(1, 2)]), vapply(gmt, `[`, character(1), 1))
hallmark_sets <- list(
  E2F_overlap_free = setdiff(hallmark_all$HALLMARK_E2F_TARGETS, core12),
  G2M_overlap_free = setdiff(hallmark_all$HALLMARK_G2M_CHECKPOINT, core12),
  Hypoxia = hallmark_all$HALLMARK_HYPOXIA
)

infer_activity <- function(expr, dataset_id) {
  z <- z_rows(expr)
  tf_net <- dor[dor$target %in% rownames(z), c("source", "target", "mor")]
  tf_counts <- table(factor(tf_net$source, levels = candidate_tfs))
  tf_eval <- names(tf_counts)[tf_counts >= 10]
  tf_res <- run_ulm(z, tf_net[tf_net$source %in% tf_eval, ], minsize = 10)
  tf_mat <- long_to_matrix(tf_res, candidate_tfs, colnames(z))

  p_net <- prog[prog$target %in% rownames(z), ]
  p_counts <- table(factor(p_net$source, levels = progeny_pathways))
  p_eval <- names(p_counts)[p_counts >= 50]
  p_res <- run_ulm(z, p_net[p_net$source %in% p_eval, ], minsize = 50)
  p_mat <- long_to_matrix(p_res, progeny_pathways, colnames(z))

  h_mat <- matrix(NA_real_, nrow = length(hallmark_sets), ncol = ncol(z),
                  dimnames = list(names(hallmark_sets), colnames(z)))
  h_counts <- integer(length(hallmark_sets)); names(h_counts) <- names(hallmark_sets)
  for (nm in names(hallmark_sets)) {
    genes <- intersect(hallmark_sets[[nm]], rownames(z))
    h_counts[nm] <- length(genes)
    if (length(genes) >= 20) h_mat[nm, ] <- colMeans(z[genes, , drop = FALSE])
  }
  coverage <- rbind(
    data.frame(dataset = dataset_id, family = "TF", feature = candidate_tfs,
               measured_members = as.integer(tf_counts), minimum = 10,
               evaluable = as.integer(tf_counts) >= 10),
    data.frame(dataset = dataset_id, family = "PROGENy", feature = progeny_pathways,
               measured_members = as.integer(p_counts), minimum = 50,
               evaluable = as.integer(p_counts) >= 50),
    data.frame(dataset = dataset_id, family = "Hallmark", feature = names(hallmark_sets),
               measured_members = as.integer(h_counts), minimum = 20,
               evaluable = as.integer(h_counts) >= 20)
  )
  list(TF = tf_mat, PROGENy = p_mat, Hallmark = h_mat, coverage = coverage)
}

hedges_g <- function(x, group, high = "G3", low = "G2") {
  a <- x[group == high]; b <- x[group == low]
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  n1 <- length(a); n0 <- length(b); df <- n1 + n0 - 2
  if (n1 < 2 || n0 < 2) return(c(n_low=n0, n_high=n1, g=NA, variance=NA, se=NA, ci_low=NA, ci_high=NA))
  sp <- sqrt(((n1 - 1) * var(a) + (n0 - 1) * var(b)) / df)
  if (!is.finite(sp) || sp == 0) return(c(n_low=n0, n_high=n1, g=NA, variance=NA, se=NA, ci_low=NA, ci_high=NA))
  J <- 1 - 3 / (4 * df - 1)
  g <- J * (mean(a) - mean(b)) / sp
  v <- (n1 + n0) / (n1 * n0) + g^2 / (2 * df)
  c(n_low=n0, n_high=n1, g=g, variance=v, se=sqrt(v),
    ci_low=g - 1.96 * sqrt(v), ci_high=g + 1.96 * sqrt(v))
}

cohort_effects <- function(score_list, meta, cohort, adjusted = FALSE) {
  rows <- list()
  for (family in names(score_list)[names(score_list) %in% c("TF", "PROGENy", "Hallmark")]) {
    m <- score_list[[family]][, meta$sample_id, drop = FALSE]
    for (feature in rownames(m)) {
      x <- as.numeric(m[feature, ])
      if (!all(is.finite(x))) {
        rows[[length(rows) + 1L]] <- data.frame(cohort=cohort, family=family, feature=feature,
          n_G2=sum(meta$grade=="G2"), n_G3=sum(meta$grade=="G3"), hedges_g=NA, variance=NA,
          se=NA, ci_low=NA, ci_high=NA, model_beta=NA, model_se=NA, p_value=NA)
        next
      }
      hg <- hedges_g(x, meta$grade)
      d <- data.frame(y=as.numeric(scale(x)), grade=factor(meta$grade, levels=c("G2","G3")),
                      center=factor(if ("center" %in% names(meta)) meta$center else rep("one", nrow(meta))))
      fit <- if (adjusted) lm(y ~ center + grade, data=d) else lm(y ~ grade, data=d)
      co <- summary(fit)$coefficients["gradeG3", ]
      rows[[length(rows) + 1L]] <- data.frame(cohort=cohort, family=family, feature=feature,
        n_G2=hg["n_low"], n_G3=hg["n_high"], hedges_g=hg["g"], variance=hg["variance"],
        se=hg["se"], ci_low=hg["ci_low"], ci_high=hg["ci_high"],
        model_beta=co["Estimate"], model_se=co["Std. Error"], p_value=co["Pr(>|t|)"])
    }
  }
  out <- do.call(rbind, rows)
  out$BH_family_cohort <- ave(out$p_value, out$family, FUN=function(x) p.adjust(x, "BH"))
  out
}

write_activity_long <- function(a, dataset_id, file) {
  rows <- list()
  for (fam in c("TF", "PROGENy", "Hallmark")) {
    m <- a[[fam]]
    idx <- which(!is.na(m), arr.ind = TRUE)
    rows[[fam]] <- data.frame(dataset=dataset_id, family=fam,
      feature=rownames(m)[idx[,1]], sample_id=colnames(m)[idx[,2]], activity=m[idx])
  }
  write.table(do.call(rbind, rows), file, sep="\t", quote=FALSE, row.names=FALSE)
}

# Patient bulk cohorts: activity is inferred only after all locks and resource hashes exist.
dev_expr <- read_matrix(file.path(root, "results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"))
dev_meta0 <- read.delim(file.path(root, "results/gate4/emtab7264_G2_G3_development_sample_map.tsv"), check.names=FALSE)
dev_meta <- data.frame(sample_id=dev_meta0$sample_id, grade=dev_meta0$grade_binary, center=dev_meta0$center)
ext_expr <- read_matrix(file.path(root, "results/gate17/gate17_external_full_gene_log2cpm.tsv.gz"))
ext_meta0 <- read.delim(file.path(root, "results/gate17/gate17_external_feature_scores.tsv"), check.names=FALSE)
ext_meta <- data.frame(sample_id=ext_meta0$sample_id, grade=ext_meta0$grade)
ord_expr_all <- read_matrix(file.path(root, "results/gate21/gate21_gse303334_log2cpm_gene_matrix.tsv.gz"))
ord_meta0 <- read.delim(file.path(root, "config/gate21_sample_lock.tsv"), check.names=FALSE)
ord_meta <- ord_meta0[ord_meta0$primary_ordinal, c("sample_id", "grade_label", "grade_numeric")]
names(ord_meta)[2] <- "grade"

stopifnot(nrow(dev_meta)==56L, nrow(ext_meta)==47L, nrow(ord_meta)==22L,
          all(dev_meta$sample_id %in% colnames(dev_expr)), all(ext_meta$sample_id %in% colnames(ext_expr)),
          all(ord_meta$sample_id %in% colnames(ord_expr_all)))
dev_act <- infer_activity(dev_expr[, dev_meta$sample_id], "E-MTAB-7264")
ext_act <- infer_activity(ext_expr[, ext_meta$sample_id], "GSE299759")
ord_act <- infer_activity(ord_expr_all[, ord_meta$sample_id], "GSE303334")
coverage <- rbind(dev_act$coverage, ext_act$coverage, ord_act$coverage)
write.table(coverage, file.path(res_dir, "gate23_activity_resource_coverage.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
write_activity_long(dev_act, "E-MTAB-7264", file.path(res_dir, "gate23_development_sample_activities.tsv"))
write_activity_long(ext_act, "GSE299759", file.path(res_dir, "gate23_external_sample_activities.tsv"))
write_activity_long(ord_act, "GSE303334", file.path(res_dir, "gate23_ordinal_sample_activities.tsv"))

bulk_eff <- rbind(cohort_effects(dev_act, dev_meta, "E-MTAB-7264", adjusted=TRUE),
                  cohort_effects(ext_act, ext_meta, "GSE299759", adjusted=FALSE))
write.table(bulk_eff, file.path(res_dir, "gate23_bulk_activity_effects.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

bulk_support <- merge(
  bulk_eff[bulk_eff$cohort=="E-MTAB-7264", c("family","feature","hedges_g","BH_family_cohort")],
  bulk_eff[bulk_eff$cohort=="GSE299759", c("family","feature","hedges_g","BH_family_cohort")],
  by=c("family","feature"), all=TRUE, suffixes=c("_development","_external"))
bulk_support$direction_concordant <- with(bulk_support,
  is.finite(hedges_g_development) & is.finite(hedges_g_external) &
  sign(hedges_g_development)==sign(hedges_g_external))
bulk_support$bulk_supported <- with(bulk_support, direction_concordant &
  BH_family_cohort_development < 0.10 & BH_family_cohort_external < 0.10)
bulk_support$patient_direction <- sign(rowMeans(bulk_support[,c("hedges_g_development","hedges_g_external")], na.rm=TRUE))
write.table(bulk_support, file.path(res_dir, "gate23_bulk_activity_support.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# Vectorized 200,000-permutation Kendall tau-b for the complete activity family.
perm_kendall <- function(score_matrix, grade, B=200000L, seed=230303334L, chunk=2000L) {
  score_matrix <- score_matrix[apply(score_matrix, 1, function(x) all(is.finite(x))), , drop=FALSE]
  pairs <- combn(seq_along(grade), 2)
  sx <- apply(score_matrix, 1, function(x) sign(x[pairs[1,]] - x[pairs[2,]]))
  if (is.null(dim(sx))) sx <- matrix(sx, ncol=1)
  sg_obs <- sign(grade[pairs[1,]] - grade[pairs[2,]])
  den_g <- sum(sg_obs != 0)
  den_x <- colSums(sx != 0)
  obs <- as.numeric(crossprod(sg_obs, sx)) / sqrt(den_g * den_x)
  exceed <- integer(ncol(sx))
  set.seed(seed)
  done <- 0L
  while (done < B) {
    b <- min(chunk, B-done)
    pm <- t(replicate(b, sample(grade, replace=FALSE)))
    sg <- sign(pm[,pairs[1,],drop=FALSE] - pm[,pairs[2,],drop=FALSE])
    vals <- sweep(sg %*% sx, 2, sqrt(den_g * den_x), "/")
    exceed <- exceed + colSums(abs(vals) >= rep(abs(obs), each=b) - 1e-15)
    done <- done + b
  }
  data.frame(feature=rownames(score_matrix), kendall_tau_b=obs,
             permutation_p_two_sided=(1+exceed)/(B+1), permutations=B)
}

ordinal_rows <- list()
for (fam in c("TF","PROGENy","Hallmark")) {
  x <- perm_kendall(ord_act[[fam]][, ord_meta$sample_id, drop=FALSE], ord_meta$grade_numeric)
  x$family <- fam
  x$BH_family <- p.adjust(x$permutation_p_two_sided, "BH")
  ordinal_rows[[fam]] <- x
}
ordinal_stats <- do.call(rbind, ordinal_rows)
write.table(ordinal_stats, file.path(res_dir, "gate23_gse303334_ordinal_activity.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# Disease-matched perturbations: all six line-specific contrasts are retained.
pert_meta <- read.delim(file.path(root, "config/gate22_sample_lock.tsv"), check.names=FALSE)
datasets <- c("GSE156565","GSE248490","GSE289237","GSE261434")
pert_acts <- list(); pert_cov <- list(); pert_long <- list()
for (ds in datasets) {
  m <- read_matrix(file.path(res_dir, paste0("../gate22/gate22_", ds, "_normalized_log_expression.tsv.gz")))
  md <- pert_meta[pert_meta$dataset==ds, ]
  a <- infer_activity(m[,md$sample_id], ds)
  pert_acts[[ds]] <- a; pert_cov[[ds]] <- a$coverage
  for (fam in c("TF","PROGENy","Hallmark")) {
    am <- a[[fam]]; idx <- which(!is.na(am), arr.ind=TRUE)
    pert_long[[length(pert_long)+1L]] <- data.frame(dataset=ds,family=fam,feature=rownames(am)[idx[,1]],
      sample_id=colnames(am)[idx[,2]],activity=am[idx])
  }
}
write.table(do.call(rbind, pert_cov), file.path(res_dir,"gate23_perturbation_activity_coverage.tsv"), sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind, pert_long), file.path(res_dir,"gate23_perturbation_sample_activities.tsv"), sep="\t",quote=FALSE,row.names=FALSE)

contrast_defs <- data.frame(
  contrast_id=c("GSE156565_HIF1A","GSE156565_EPAS1","GSE248490_SIRT1","GSE289237_HMGA2","GSE261434_L2975","GSE261434_SW1353"),
  dataset=c("GSE156565","GSE156565","GSE248490","GSE289237","GSE261434","GSE261434"),
  cell_line=c("SW1353","SW1353","SW1353","SW1353","L2975","SW1353"),
  treatment=c("siHIF1A","siEPAS1","shSIRT1","HMGA2_OE","enasidenib","enasidenib"),
  control=c("siNC","siNC","shFirefly","scrambled_control","DMSO","DMSO"),
  expectation=c("reversal","reversal","reversal","concordance","reversal","reversal"))
pert_rows <- list()
for (i in seq_len(nrow(contrast_defs))) {
  cd <- contrast_defs[i,]
  md <- pert_meta[pert_meta$dataset==cd$dataset & pert_meta$cell_line==cd$cell_line &
                  pert_meta$condition %in% c(cd$treatment,cd$control),]
  grp <- ifelse(md$condition==cd$treatment,"treatment","control")
  for (fam in c("TF","PROGENy","Hallmark")) {
    am <- pert_acts[[cd$dataset]][[fam]][,md$sample_id,drop=FALSE]
    for (feature in rownames(am)) {
      x <- as.numeric(am[feature,])
      if (!all(is.finite(x))) next
      hg <- hedges_g(x, grp, high="treatment", low="control")
      p <- tryCatch(t.test(x[grp=="treatment"],x[grp=="control"],var.equal=FALSE)$p.value,error=function(e) NA_real_)
      pert_rows[[length(pert_rows)+1L]] <- data.frame(contrast_id=cd$contrast_id,dataset=cd$dataset,
        cell_line=cd$cell_line,expectation=cd$expectation,family=fam,feature=feature,
        n_control=hg["n_low"],n_treatment=hg["n_high"],hedges_g_treatment_minus_control=hg["g"],
        variance=hg["variance"],ci_low=hg["ci_low"],ci_high=hg["ci_high"],p_value=p)
    }
  }
}
pert_eff <- do.call(rbind, pert_rows)
pert_eff$BH_global_family <- ave(pert_eff$p_value, pert_eff$family, FUN=function(x)p.adjust(x,"BH"))
write.table(pert_eff,file.path(res_dir,"gate23_perturbation_activity_effects.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Cross-layer closure uses only bulk-supported activities and the frozen axis counting rule.
closure_rows <- list()
for (i in which(bulk_support$bulk_supported)) {
  bs <- bulk_support[i,]
  pe <- pert_eff[pert_eff$family==bs$family & pert_eff$feature==bs$feature,]
  if (!nrow(pe)) next
  pe$expected_sign <- ifelse(pe$expectation=="concordance",bs$patient_direction,-bs$patient_direction)
  pe$direction_pass <- sign(pe$hedges_g_treatment_minus_control)==pe$expected_sign
  pe$contrast_pass <- pe$direction_pass & pe$BH_global_family < 0.10
  axis_pass <- c(
    HIF1A=pe$contrast_pass[match("GSE156565_HIF1A",pe$contrast_id)],
    EPAS1=pe$contrast_pass[match("GSE156565_EPAS1",pe$contrast_id)],
    SIRT1=pe$contrast_pass[match("GSE248490_SIRT1",pe$contrast_id)],
    HMGA2=pe$contrast_pass[match("GSE289237_HMGA2",pe$contrast_id)])
  ena <- pe[pe$contrast_id %in% c("GSE261434_L2975","GSE261434_SW1353"),]
  enasidenib_pass <- nrow(ena)==2 && all(ena$direction_pass) && any(ena$BH_global_family<0.10)
  axis_pass <- c(axis_pass, enasidenib=enasidenib_pass)
  axis_pass[is.na(axis_pass)] <- FALSE
  closure_rows[[length(closure_rows)+1L]] <- data.frame(family=bs$family,feature=bs$feature,
    patient_direction=bs$patient_direction,axes_passed=sum(axis_pass),
    passing_axes=paste(names(axis_pass)[axis_pass],collapse=";"),perturbation_recurrence=sum(axis_pass)>=2)
}
closure <- if (length(closure_rows)) do.call(rbind,closure_rows) else data.frame(
  family=character(),feature=character(),patient_direction=numeric(),axes_passed=integer(),
  passing_axes=character(),perturbation_recurrence=logical())
write.table(closure,file.path(res_dir,"gate23_cross_layer_activity_closure.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Canonical WGCNA preservation of the two frozen modules.
common0 <- intersect(rownames(dev_expr),rownames(ext_expr))
sd_dev <- apply(dev_expr[common0,dev_meta$sample_id,drop=FALSE],1,sd)
sd_ext <- apply(ext_expr[common0,ext_meta$sample_id,drop=FALSE],1,sd)
common <- common0[is.finite(sd_dev) & sd_dev>0 & is.finite(sd_ext) & sd_ext>0]
stopifnot(all(intersect(c(core12,p7),common0) %in% common))
mad_dev <- apply(dev_expr[common,dev_meta$sample_id,drop=FALSE],1,mad)
background <- names(sort(mad_dev,decreasing=TRUE))[seq_len(min(3000,length(mad_dev)))]
background <- unique(c(background,intersect(c(core12,p7),common)))
write.table(data.frame(gene_symbol=background,development_MAD=mad_dev[background],
  forced_module_gene=background %in% c(core12,p7)),file.path(res_dir,"gate23_wgcna_background.tsv"),
  sep="\t",quote=FALSE,row.names=FALSE)

run_preservation <- function(ref_expr,test_expr,ref_samples,test_samples,module_genes,module_name,direction) {
  genes <- background
  dat_ref <- as.data.frame(t(ref_expr[genes,ref_samples,drop=FALSE]))
  dat_test <- as.data.frame(t(test_expr[genes,test_samples,drop=FALSE]))
  colors <- ifelse(genes %in% module_genes,"turquoise","grey")
  names(colors) <- genes
  mp <- modulePreservation(
    multiData=list(reference=list(data=dat_ref),test=list(data=dat_test)),
    multiColor=list(reference=colors),dataIsExpr=TRUE,networkType="signed",corFnc="bicor",
    corOptions="use = 'pairwise.complete.obs'",referenceNetworks=1,testNetworks=2,
    nPermutations=1000,randomSeed=2302026,maxGoldModuleSize=300,quickCor=0,
    savePermutedStatistics=FALSE,parallelCalculation=TRUE,verbose=1)
  z <- mp$preservation$Z[[1]][[2]]
  obs <- mp$preservation$observed[[1]][[2]]
  saveRDS(mp,file.path(res_dir,paste0("gate23_wgcna_",module_name,"_",gsub("[^A-Za-z0-9]+","_",direction),".rds")))
  data.frame(module=module_name,direction=direction,module_size=z["turquoise","moduleSize"],
    Zsummary=z["turquoise","Zsummary.pres"],Zdensity=z["turquoise","Zdensity.pres"],
    Zconnectivity=z["turquoise","Zconnectivity.pres"],medianRank=obs["turquoise","medianRank.pres"],
    measured_module_genes=sum(genes %in% module_genes),background_genes=length(genes))
}

preservation <- rbind(
  run_preservation(dev_expr,ext_expr,dev_meta$sample_id,ext_meta$sample_id,core12,"Core12","E-MTAB-7264_to_GSE299759"),
  run_preservation(dev_expr,ext_expr,dev_meta$sample_id,ext_meta$sample_id,p7,"P7_top30","E-MTAB-7264_to_GSE299759"),
  run_preservation(ext_expr,dev_expr,ext_meta$sample_id,dev_meta$sample_id,core12,"Core12","GSE299759_to_E-MTAB-7264"),
  run_preservation(ext_expr,dev_expr,ext_meta$sample_id,dev_meta$sample_id,p7,"P7_top30","GSE299759_to_E-MTAB-7264"))
preservation$interpretation <- ifelse(preservation$Zsummary>10,"strong",ifelse(preservation$Zsummary>=2,"moderate","no_evidence"))
preservation$primary_direction <- preservation$direction=="E-MTAB-7264_to_GSE299759"
write.table(preservation,file.path(res_dir,"gate23_wgcna_module_preservation.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Patient-level module effect forest, including low-power contextual cohorts.
score_module <- function(expr,genes,samples) colMeans(z_rows(expr[intersect(genes,rownames(expr)),samples,drop=FALSE]))
module_effect_rows <- list()
for (mod in c("Core12","P7_top30")) {
  gs <- if (mod=="Core12") core12 else p7
  ds <- score_module(dev_expr,gs,dev_meta$sample_id); hg <- hedges_g(ds,dev_meta$grade)
  module_effect_rows[[length(module_effect_rows)+1L]] <- data.frame(module=mod,cohort="E-MTAB-7264",context_role="primary_bulk",t(hg))
  es <- score_module(ext_expr,gs,ext_meta$sample_id); hg <- hedges_g(es,ext_meta$grade)
  module_effect_rows[[length(module_effect_rows)+1L]] <- data.frame(module=mod,cohort="GSE299759",context_role="primary_bulk",t(hg))
  os <- score_module(ord_expr_all,gs,ord_meta$sample_id); hg <- hedges_g(os,ord_meta$grade)
  module_effect_rows[[length(module_effect_rows)+1L]] <- data.frame(module=mod,cohort="GSE303334",context_role="low_power_ordinal_context_G3_vs_G2",t(hg))
}
sc_expr0 <- read.delim(file.path(root,"results/gate7/gate7_patient_malignant_log2cpm.tsv"),check.names=FALSE)
rownames(sc_expr0) <- sc_expr0$patient_id
sc_expr <- t(as.matrix(sc_expr0[,-1,drop=FALSE])); storage.mode(sc_expr)<-"double"
sc_meta0 <- read.delim(file.path(root,"results/gate7/gate7_patient_malignant_pseudobulk_scores.tsv"),check.names=FALSE)
sc_meta <- sc_meta0[sc_meta0$grade %in% c("low","high"),]
for (mod in c("Core12","P7_top30")) {
  gs <- if (mod=="Core12") core12 else p7
  ss <- score_module(sc_expr,gs,sc_meta$patient_id); grp <- ifelse(sc_meta$grade=="high","G3","G2")
  hg <- hedges_g(ss,grp)
  module_effect_rows[[length(module_effect_rows)+1L]] <- data.frame(module=mod,cohort="scRNA_patient_pseudobulk",context_role="descriptive_high_vs_low",t(hg))
}
module_effects <- do.call(rbind,module_effect_rows)
write.table(module_effects,file.path(res_dir,"gate23_module_effect_forest_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

sc_cohesion <- do.call(rbind,lapply(c("Core12","P7_top30"),function(mod){
  gs <- intersect(if(mod=="Core12")core12 else p7,rownames(sc_expr))
  cr <- cor(t(sc_expr[gs,,drop=FALSE]),method="spearman")
  data.frame(module=mod,patients=ncol(sc_expr),measured_genes=length(gs),
    median_pairwise_gene_spearman=median(cr[lower.tri(cr)],na.rm=TRUE),formal_WGCNA=FALSE)
}))
write.table(sc_cohesion,file.path(res_dir,"gate23_singlecell_patient_module_context.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# Published figure grammars and locked colors.
mm <- 1/25.4
save_plot <- function(p,id,w_mm,h_mm){
  ggsave(file.path(fig_dir,paste0(id,".pdf")),p,width=w_mm*mm,height=h_mm*mm,device=cairo_pdf,bg="white")
  ggsave(file.path(fig_dir,paste0(id,".png")),p,width=w_mm*mm,height=h_mm*mm,dpi=600,bg="white")
}

tf_grid <- expand.grid(cohort=c("E-MTAB-7264","GSE299759"),feature=candidate_tfs,stringsAsFactors=FALSE)
tf_heat <- merge(tf_grid,bulk_eff[bulk_eff$family=="TF",c("cohort","feature","hedges_g","BH_family_cohort")],
                 by=c("cohort","feature"),all.x=TRUE,sort=FALSE)
tf_heat <- merge(tf_heat,candidate_lock[,c("TF","consensus_rank")],by.x="feature",by.y="TF",all.x=TRUE,sort=FALSE)
tf_heat$cohort <- factor(tf_heat$cohort,levels=c("E-MTAB-7264","GSE299759"))
tf_heat$feature <- factor(tf_heat$feature,levels=rev(candidate_tfs))
write.table(tf_heat,file.path(res_dir,"gate23_G23_F01_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p1 <- ggplot(tf_heat,aes(cohort,feature,fill=hedges_g))+geom_tile(color="#FFFFFF",linewidth=.5)+
  geom_text(aes(label=ifelse(is.finite(BH_family_cohort)&BH_family_cohort<.10,"*","")),size=2.4,color="#000000")+
  scale_fill_gradient2(low="#2C7FB8",mid="#F7F7F7",high="#D6604D",midpoint=0,na.value="#D3D3D3",name="Hedges g")+
  labs(x=NULL,y=NULL)+theme_classic(base_size=8)+theme(axis.line=element_blank(),axis.ticks=element_blank())
save_plot(p1,"G23_F01_candidate_TF_effect_heatmap",170,100)

path_eff <- bulk_eff[bulk_eff$family %in% c("PROGENy","Hallmark"),]
path_eff$plot_feature <- paste(path_eff$family,path_eff$feature,sep=" | ")
path_eff$plot_size <- pmin(-log10(pmax(path_eff$BH_family_cohort,1e-300)),10)
write.table(path_eff,file.path(res_dir,"gate23_G23_F02_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p2 <- ggplot(path_eff,aes(cohort,plot_feature,color=hedges_g,size=plot_size))+geom_point(alpha=.9)+
  scale_color_gradient2(low="#67A9CF",mid="#B8B8B8",high="#D6604D",midpoint=0,name="Hedges g")+
  scale_size(range=c(1,6),name="-log10 BH")+labs(x=NULL,y=NULL)+theme_classic(base_size=7)
save_plot(p2,"G23_F02_pathway_effect_bubble",170,100)

pres_long <- rbind(data.frame(preservation,metric="medianRank",value=preservation$medianRank),
                   data.frame(preservation,metric="Zsummary",value=preservation$Zsummary))
write.table(pres_long,file.path(res_dir,"gate23_G23_F03_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p3 <- ggplot(pres_long,aes(module_size,value,color=module,shape=direction))+
  geom_point(size=3)+geom_text(aes(label=module),nudge_x=.7,size=2.4,show.legend=FALSE)+
  geom_hline(data=data.frame(metric="Zsummary",y=c(2,10),kind=c("moderate","strong")),aes(yintercept=y,color=kind),linetype=2,linewidth=.4,inherit.aes=FALSE)+
  facet_wrap(~metric,scales="free_y")+scale_x_log10()+
  scale_color_manual(values=c(Core12="#1F78B4",P7_top30="#E31A1C",moderate="#1F78B4",strong="#E31A1C"))+
  labs(x="Module size",y=NULL)+theme_classic(base_size=8)
save_plot(p3,"G23_F03_WGCNA_module_preservation",170,78)

module_effects$cohort <- factor(module_effects$cohort,levels=rev(c("E-MTAB-7264","GSE299759","GSE303334","scRNA_patient_pseudobulk")))
write.table(module_effects,file.path(res_dir,"gate23_G23_F04_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p4 <- ggplot(module_effects,aes(g,cohort)) + geom_vline(xintercept=0,color="#808080",linetype=2,linewidth=.35)+
  geom_errorbarh(aes(xmin=ci_low,xmax=ci_high),height=0,color="#231F20",linewidth=.4)+
  geom_point(shape=15,color="#333399",size=2.5)+facet_wrap(~module,ncol=1)+
  labs(x="Hedges g (higher minus lower grade)",y=NULL)+theme_bw(base_size=8)+
  theme(strip.background=element_blank(),panel.grid.minor=element_blank(),panel.grid.major.y=element_blank())
save_plot(p4,"G23_F04_module_effect_forest",120,120)

pert_plot <- pert_eff
pert_plot$activity <- paste(pert_plot$family,pert_plot$feature,sep=" | ")
activity_levels <- rev(c(paste("TF",candidate_tfs,sep=" | "),paste("PROGENy",progeny_pathways,sep=" | "),paste("Hallmark",names(hallmark_sets),sep=" | ")))
pert_plot$activity <- factor(pert_plot$activity,levels=activity_levels)
pert_plot$contrast_id <- factor(pert_plot$contrast_id,levels=contrast_defs$contrast_id)
write.table(pert_plot,file.path(res_dir,"gate23_G23_F05_source.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p5 <- ggplot(pert_plot,aes(contrast_id,activity,fill=hedges_g_treatment_minus_control))+geom_tile(color="#FFFFFF",linewidth=.25)+
  geom_text(aes(label=ifelse(BH_global_family<.10,"*","")),size=1.8,color="#000000")+
  scale_fill_gradient2(low="#2C7FB8",mid="#F7F7F7",high="#D6604D",midpoint=0,na.value="#D3D3D3",name="Hedges g")+
  labs(x=NULL,y=NULL)+theme_classic(base_size=6.5)+theme(axis.text.x=element_text(angle=45,hjust=1),axis.line=element_blank(),axis.ticks=element_blank())
save_plot(p5,"G23_F05_perturbation_activity_heatmap",170,112)

primary_preserved <- any(preservation$primary_direction & preservation$Zsummary>=2)
activity_closed <- nrow(closure)>0 && any(closure$perturbation_recurrence)
status <- if (primary_preserved && activity_closed) "PASS_CROSS_LAYER_REGULATORY_AND_MODULE_SUPPORT" else if (primary_preserved || activity_closed) "COMPLETE_PARTIAL_SUPPORT_ONLY" else "COMPLETE_CROSS_LAYER_SUPPORT_NOT_ESTABLISHED"
summary_tab <- data.frame(item=c("gate_status","development_n","external_n","ordinal_n","candidate_TF_n","candidate_TF_evaluable_all_primary_cohorts","bulk_supported_TF_n","bulk_supported_PROGENy_n","bulk_supported_Hallmark_n","cross_layer_closed_activity_n","primary_preserved_module_n","primary_max_Zsummary"),
  value=c(status,nrow(dev_meta),nrow(ext_meta),nrow(ord_meta),length(candidate_tfs),
    sum(candidate_tfs %in% intersect(rownames(dev_act$TF)[apply(dev_act$TF,1,function(x)all(is.finite(x)))],rownames(ext_act$TF)[apply(ext_act$TF,1,function(x)all(is.finite(x)))])),
    sum(bulk_support$family=="TF" & bulk_support$bulk_supported),sum(bulk_support$family=="PROGENy" & bulk_support$bulk_supported),sum(bulk_support$family=="Hallmark" & bulk_support$bulk_supported),
    if(nrow(closure))sum(closure$perturbation_recurrence)else 0,sum(preservation$primary_direction & preservation$Zsummary>=2),max(preservation$Zsummary[preservation$primary_direction])))
write.table(summary_tab,file.path(res_dir,"gate23_gate_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(status,file.path(res_dir,"gate23_status.txt"))

fig_files <- list.files(fig_dir,pattern="^G23_F.*\\.(pdf|png)$",full.names=TRUE)
manifest <- data.frame(file=basename(fig_files),bytes=file.info(fig_files)$size,
  sha256=vapply(fig_files,digest,character(1),algo="sha256",file=TRUE),
  figure_id=sub("^(G23_F[0-9]{2}).*$","\\1",basename(fig_files)),
  contract="config/gate23_figure_contract.tsv",status="GENERATED_BY_LOCKED_PUBLISHED_CONTRACT")
write.table(manifest,file.path(res_dir,"gate23_figure_provenance_manifest.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
output_files <- list.files(res_dir,full.names=TRUE,recursive=FALSE)
output_manifest <- data.frame(file=basename(output_files),bytes=file.info(output_files)$size,
  sha256=vapply(output_files,digest,character(1),algo="sha256",file=TRUE))
write.table(output_manifest,file.path(res_dir,"gate23_output_manifest_preverification.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write_json(list(timestamp=format(Sys.time(),tz="UTC",usetz=TRUE),R=R.version.string,
  packages=list(decoupleR=as.character(packageVersion("decoupleR")),dorothea="1.23.0",progeny="1.34.0",WGCNA=as.character(packageVersion("WGCNA")),ggplot2=as.character(packageVersion("ggplot2"))),
  seeds=list(WGCNA=2302026L,ordinal=230303334L,plot=230022L)),file.path(res_dir,"gate23_environment.json"),pretty=TRUE,auto_unbox=TRUE)
cat(status,"\n")
