#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(digest))
options(stringsAsFactors = FALSE)
root <- normalizePath(".", mustWork = TRUE)
res <- file.path(root, "results/gate17"); fig <- file.path(root, "figures/gate17")
checks <- list()
add <- function(name, observed, expected, tolerance = 0) {
  pass <- if (is.numeric(observed) && is.numeric(expected)) {
    length(observed) == length(expected) && all(abs(observed - expected) <= tolerance)
  } else identical(as.character(observed), as.character(expected))
  checks[[length(checks)+1L]] <<- data.frame(check=name, observed=paste(observed,collapse=";"), expected=paste(expected,collapse=";"), status=ifelse(pass,"PASS","FAIL"))
}

dev <- read.delim(file.path(res, "gate17_development_feature_scores.tsv"), check.names = FALSE)
ext <- read.delim(file.path(res, "gate17_external_feature_scores.tsv"), check.names = FALSE)
add("development_n", nrow(dev), 56)
add("external_n", nrow(ext), 47)
add("development_grade_counts", as.integer(table(factor(dev$grade, levels=c("G2","G3")))), c(39,17))
add("external_grade_counts", as.integer(table(factor(ext$grade, levels=c("G2","G3")))), c(29,18))
add("cohorts_not_merged", length(intersect(dev$sample_id, ext$sample_id)), 0)

full_df <- read.delim(gzfile(file.path(res, "gate17_external_full_gene_log2cpm.tsv.gz")), check.names = FALSE)
rownames(full_df) <- full_df[[1]]; full <- as.matrix(full_df[,-1,drop=FALSE]); storage.mode(full) <- "double"
g6_df <- read.delim(gzfile(file.path(root, "results/gate6/gate6_external_30gene_log2cpm.tsv.gz")), check.names = FALSE)
rownames(g6_df) <- g6_df[[1]]; g6 <- as.matrix(g6_df[,-1,drop=FALSE]); storage.mode(g6) <- "double"
add("external_full_replays_gate6_30", max(abs(full[rownames(g6),colnames(g6)]-g6)), 0, 1e-12)

core12 <- c("ASPM","CCNA2","CDCA8","CENPE","CENPF","CKAP2L","DEPDC1","KIF20A","NUSAP1","PLK1","SGO1","TOP2A")
manual_ext <- colMeans(t(scale(t(full[core12, ext$sample_id, drop=FALSE]))))
add("external_core12_score_replay", ext$core12_score, unname(manual_ext), 1e-12)

hedges <- read.delim(file.path(res, "gate17_cohort_hedges_g.tsv"))
calc_g <- function(x, grade) {
  a<-x[grade=="G3"]; b<-x[grade=="G2"]; df<-length(a)+length(b)-2
  sp<-sqrt(((length(a)-1)*var(a)+(length(b)-1)*var(b))/df)
  (1-3/(4*df-1))*(mean(a)-mean(b))/sp
}
gdev <- calc_g(dev$core12_score,dev$grade); gext<-calc_g(ext$core12_score,ext$grade)
add("primary_hedges_g_replay", hedges$hedges_g[hedges$feature=="core12_score"], c(gdev,gext), 1e-12)
add("all_frozen_features_retained", length(unique(hedges$feature)), 14)

meta <- read.delim(file.path(res, "gate17_two_cohort_meta_results.tsv"))
primary <- meta[meta$feature=="core12_score",]
z <- hedges[hedges$feature=="core12_score",]
wf <- 1/z$variance; fixed <- sum(wf*z$hedges_g)/sum(wf)
Q <- sum(wf*(z$hedges_g-fixed)^2); I2 <- max(0,(Q-1)/Q)*100
add("primary_fixed_replay", primary$fixed, fixed, 1e-12)
add("primary_Q_replay", primary$Q, Q, 1e-12)
add("primary_I2_replay", primary$I2_percent, I2, 1e-10)
add("primary_direction_concordant", primary$direction_concordant, TRUE)
add("primary_HK_interval_crosses_zero", primary$reml_ci_low_hk < 0 && primary$reml_ci_high_hk > 0, TRUE)
add("primary_contract_status", primary$supported, FALSE)

models <- read.delim(file.path(res,"gate17_cohort_grade_models.tsv"))
add("development_model_center_adjusted", unique(models$adjusted_for[models$cohort=="E-MTAB-7264"]), "center")
add("external_model_unadjusted", unique(models$adjusted_for[models$cohort=="GSE299759"]), "none")
add("primary_cohort_models_positive", all(models$standardized_beta[models$feature=="core12_score"]>0), TRUE)

figs <- c("G17_F01_two_cohort_meta_forest.png","G17_F01_two_cohort_meta_forest.pdf",
          "G17_F02_cohort_feature_effect_heatmap.png","G17_F02_cohort_feature_effect_heatmap.pdf")
add("all_figures_nonempty", all(file.exists(file.path(fig,figs)) & file.info(file.path(fig,figs))$size>1000), TRUE)
fm <- read.delim(file.path(res,"gate17_figure_provenance_manifest.tsv"))
add("figure_provenance_complete", nrow(fm),4)
add("published_sources_named", all(grepl("Cochrane|Nicolle",fm$published_source)), TRUE)
fps <- read.delim(file.path(res,"gate17_input_fingerprints.tsv"),check.names=FALSE)
ok <- all(file.exists(fps$file)) && all(file.info(fps$file)$size==fps$bytes) && all(vapply(fps$file,digest,character(1),algo="sha256",file=TRUE)==fps$sha256)
add("input_fingerprints_replay",ok,TRUE)

audit <- do.call(rbind,checks)
write.table(audit,file.path(res,"gate17_independent_replay_audit.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
if(any(audit$status!="PASS")){print(audit[audit$status!="PASS",]);stop("Gate17 replay failed")}
cat("PASS",nrow(audit),"of",nrow(audit),"independent checks\n")
