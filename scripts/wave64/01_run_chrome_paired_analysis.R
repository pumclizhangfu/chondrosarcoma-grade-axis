#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survival)
  library(sandwich)
  library(lmtest)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: 01_run_chrome_paired_analysis.R /path/to/GSE280135_metadata.csv.gz")
}

script_path <- sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())][1])
root <- normalizePath(file.path(dirname(script_path), "../.."), mustWork = TRUE)
out <- file.path(root, "results", "wave64_chrome_paired_analysis")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

seed <- 640135L
n_perm <- 100000L
n_boot <- 10000L

normalize_l_id <- function(x) {
  x <- toupper(trimws(as.character(x)))
  sub("^L0+", "L", x)
}

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}

chrome_path <- normalizePath(args[[1]], mustWork = TRUE)
chrome <- read.csv(chrome_path, check.names = FALSE, stringsAsFactors = FALSE)
overlap <- read_tsv(file.path(root, "results", "wave63_conditional_methylation_audit",
                              "gse280135_gse299759_exact_patient_overlap.tsv"))
gate6 <- read_tsv(file.path(root, "results", "gate6", "gate6_external_evaluated_predictions.tsv"))
gate17 <- read_tsv(file.path(root, "results", "gate17", "gate17_external_feature_scores.tsv"))

stopifnot(nrow(chrome) == 69L)
eligible <- overlap[tolower(as.character(overlap$include_primary_contrast)) %in% c("true", "1"), ]
stopifnot(nrow(eligible) == 44L)

chrome$join_id <- normalize_l_id(chrome$L_ID)
eligible$join_id <- normalize_l_id(eligible$L_ID)
gate6$join_id <- normalize_l_id(gate6$sample_id)
gate17$join_id <- normalize_l_id(gate17$sample_id)

if (anyDuplicated(chrome$join_id) || anyDuplicated(eligible$join_id) ||
    anyDuplicated(gate6$join_id) || anyDuplicated(gate17$join_id)) {
  stop("One-to-one join requirement failed")
}

keep_chrome <- c(
  "join_id", "L_ID", "Patient_ID", "Basename", "Diagnosis", "Grade", "Pri_Rec_Met",
  "Anatomical_Location", "Age", "Sex", "IDH_Status_General", "IDH_Status",
  "CHROME_NUMERICAL", "CHROME_CATEGORICAL", "Date_of_Surgery", "Date_Last_Followup",
  "Date_of_Recurrence", "Date_of_Metastasis", "Status"
)
paired <- merge(eligible[c("join_id", "repository_sample_id", "patient_or_case_id", "grade_canonical")],
                chrome[keep_chrome], by = "join_id", all.x = TRUE, all.y = FALSE, sort = FALSE)
paired <- merge(paired,
                gate6[c("join_id", "sample_id", "raw_probability_G3", "calibrated_probability_G3")],
                by = "join_id", all.x = TRUE, all.y = FALSE, sort = FALSE)
paired <- merge(paired,
                gate17[c("join_id", "core12_score", "P7_top30_score")],
                by = "join_id", all.x = TRUE, all.y = FALSE, sort = FALSE)
paired <- paired[match(eligible$join_id, paired$join_id), ]

if (nrow(paired) != 44L || any(is.na(paired$L_ID))) stop("Paired population reconstruction failed")
if (!all(paired$grade_canonical %in% c("G2", "G3"))) stop("Non-G2/G3 specimen entered analysis")
if (!all(as.character(paired$Grade) == sub("G", "", paired$grade_canonical))) stop("Grade mismatch")
if (!all(paired$Pri_Rec_Met == "Primary")) stop("Non-primary specimen entered analysis")

date_columns <- c("Date_of_Surgery", "Date_Last_Followup", "Date_of_Recurrence", "Date_of_Metastasis")
for (column in date_columns) paired[[column]] <- as.Date(paired[[column]], format = "%d-%m-%Y")

event_matrix <- cbind(
  recurrence = as.numeric(paired$Date_of_Recurrence),
  metastasis = as.numeric(paired$Date_of_Metastasis),
  disease_death = ifelse(paired$Status == "dead of disease",
                         as.numeric(paired$Date_Last_Followup), NA_real_)
)
first_event_numeric <- apply(event_matrix, 1L, function(z) {
  if (all(is.na(z))) NA_real_ else min(z, na.rm = TRUE)
})
paired$dfs_event <- as.integer(!is.na(first_event_numeric))
paired$dfs_analysis_date <- as.Date(ifelse(paired$dfs_event == 1L,
                                           first_event_numeric,
                                           as.numeric(paired$Date_Last_Followup)),
                                    origin = "1970-01-01")
paired$dfs_days <- as.numeric(paired$dfs_analysis_date - paired$Date_of_Surgery)
paired$dfs_months <- paired$dfs_days / 30.4375
paired$grade_G3 <- as.integer(paired$grade_canonical == "G3")
paired$IDH_WT <- as.integer(paired$IDH_Status_General == "WT")

primary_variables <- c("CHROME_NUMERICAL", "calibrated_probability_G3", "core12_score",
                       "P7_top30_score", "grade_G3", "IDH_WT", "dfs_months", "dfs_event")
missingness <- data.frame(
  variable = primary_variables,
  n_missing = vapply(primary_variables, function(x) sum(is.na(paired[[x]])), integer(1)),
  n_complete = vapply(primary_variables, function(x) sum(!is.na(paired[[x]])), integer(1)),
  stringsAsFactors = FALSE
)
write.table(missingness, file.path(out, "wave64_missingness.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
if (any(missingness$n_missing > 0L)) stop("Complete-case gate failed")
if (any(paired$dfs_days <= 0)) stop("Non-positive survival time")

# Reproduce the publication's event count before restricting to the paired subset.
parse_date <- function(x) as.Date(x, format = "%d-%m-%Y")
chrome_rec <- !is.na(parse_date(chrome$Date_of_Recurrence))
chrome_met <- !is.na(parse_date(chrome$Date_of_Metastasis))
chrome_dod <- chrome$Status == "dead of disease"
publication_event_count <- sum(chrome_rec | chrome_met | chrome_dod)
if (publication_event_count != 13L) stop("Published CHROME event definition was not reproduced")

event_audit <- data.frame(
  population = c("GSE280135_all_discovery", "paired_G2_G3"),
  n = c(nrow(chrome), nrow(paired)),
  recurrence = c(sum(chrome_rec), sum(!is.na(paired$Date_of_Recurrence))),
  metastasis = c(sum(chrome_met), sum(!is.na(paired$Date_of_Metastasis))),
  disease_related_death = c(sum(chrome_dod), sum(paired$Status == "dead of disease")),
  unique_dfs_events = c(publication_event_count, sum(paired$dfs_event)),
  minimum_time_months = c(NA_real_, min(paired$dfs_months)),
  median_time_months = c(NA_real_, median(paired$dfs_months)),
  maximum_time_months = c(NA_real_, max(paired$dfs_months)),
  stringsAsFactors = FALSE
)
write.table(event_audit, file.path(out, "wave64_survival_event_audit.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

score_map <- c(
  model30_probability = "calibrated_probability_G3",
  core12_post_external = "core12_score",
  P7_top30 = "P7_top30_score"
)

spearman_stat <- function(x, y) {
  suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
}

cross_rows <- list()
loo_rows <- list()
for (i in seq_along(score_map)) {
  score_name <- names(score_map)[[i]]
  column <- unname(score_map[[i]])
  x <- paired[[column]]
  y <- paired$CHROME_NUMERICAL
  observed <- spearman_stat(x, y)

  # Spearman is Pearson correlation of ranks; permutation is vectorized on centered ranks.
  xr <- rank(x, ties.method = "average")
  yr <- rank(y, ties.method = "average")
  xc <- xr - mean(xr)
  yc <- yr - mean(yr)
  denominator <- sqrt(sum(xc ^ 2) * sum(yc ^ 2))
  set.seed(seed + i)
  permuted <- numeric(n_perm)
  for (b in seq_len(n_perm)) permuted[[b]] <- sum(xc * sample(yc, replace = FALSE)) / denominator
  permutation_p <- (1 + sum(abs(permuted) >= abs(observed))) / (n_perm + 1)

  set.seed(seed + 100L + i)
  boot <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    index <- sample.int(length(x), replace = TRUE)
    boot[[b]] <- spearman_stat(x[index], y[index])
  }
  boot <- boot[is.finite(boot)]
  interval <- unname(quantile(boot, c(0.025, 0.975), type = 7))

  cross_rows[[i]] <- data.frame(
    score = score_name,
    role = ifelse(i == 1L, "primary", "secondary"),
    n = length(x),
    spearman_rho = observed,
    bootstrap_ci_low = interval[[1]],
    bootstrap_ci_high = interval[[2]],
    permutation_p_two_sided = permutation_p,
    permutations = n_perm,
    bootstrap_replicates = length(boot),
    stringsAsFactors = FALSE
  )

  loo <- vapply(seq_along(x), function(j) spearman_stat(x[-j], y[-j]), numeric(1))
  loo_rows[[i]] <- data.frame(
    score = score_name,
    omitted_join_id = paired$join_id,
    omitted_L_ID = paired$L_ID,
    spearman_rho = loo,
    stringsAsFactors = FALSE
  )
}

cross <- do.call(rbind, cross_rows)
cross$BH_q_within_secondary_family <- NA_real_
secondary <- cross$role == "secondary"
cross$BH_q_within_secondary_family[secondary] <- p.adjust(
  cross$permutation_p_two_sided[secondary], method = "BH"
)
write.table(cross, file.path(out, "wave64_crossomic_correlations.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

loo <- do.call(rbind, loo_rows)
write.table(loo, file.path(out, "wave64_leave_one_patient_out_correlations.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
loo_summary <- aggregate(spearman_rho ~ score, data = loo,
                         FUN = function(x) c(min = min(x), median = median(x), max = max(x)))
loo_summary <- data.frame(
  score = loo_summary$score,
  minimum_rho = loo_summary$spearman_rho[, "min"],
  median_rho = loo_summary$spearman_rho[, "median"],
  maximum_rho = loo_summary$spearman_rho[, "max"],
  direction_positive_all_omissions = loo_summary$spearman_rho[, "min"] > 0,
  stringsAsFactors = FALSE
)
write.table(loo_summary, file.path(out, "wave64_leave_one_patient_out_summary.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)

adjusted_rows <- list()
for (i in seq_along(score_map)) {
  score_name <- names(score_map)[[i]]
  column <- unname(score_map[[i]])
  model_data <- data.frame(
    chrome_z = as.numeric(scale(paired$CHROME_NUMERICAL)),
    score_z = as.numeric(scale(paired[[column]])),
    grade_G3 = paired$grade_G3,
    IDH_WT = paired$IDH_WT
  )
  fit <- lm(chrome_z ~ score_z + grade_G3 + IDH_WT, data = model_data)
  robust <- coeftest(fit, vcov. = vcovHC(fit, type = "HC3"))
  estimate <- robust["score_z", "Estimate"]
  standard_error <- robust["score_z", "Std. Error"]
  critical <- qt(0.975, df = fit$df.residual)
  adjusted_rows[[i]] <- data.frame(
    score = score_name,
    role = ifelse(i == 1L, "primary", "secondary"),
    n = nrow(model_data),
    standardized_beta = estimate,
    HC3_standard_error = standard_error,
    ci_low = estimate - critical * standard_error,
    ci_high = estimate + critical * standard_error,
    HC3_p_two_sided = robust["score_z", "Pr(>|t|)"],
    grade_G3_beta = coef(fit)[["grade_G3"]],
    IDH_WT_beta = coef(fit)[["IDH_WT"]],
    model_R2 = summary(fit)$r.squared,
    adjusted_R2 = summary(fit)$adj.r.squared,
    stringsAsFactors = FALSE
  )
}
adjusted <- do.call(rbind, adjusted_rows)
adjusted$BH_q_within_secondary_family <- NA_real_
secondary <- adjusted$role == "secondary"
adjusted$BH_q_within_secondary_family[secondary] <- p.adjust(
  adjusted$HC3_p_two_sided[secondary], method = "BH"
)
write.table(adjusted, file.path(out, "wave64_crossomic_grade_idh_adjusted_models.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

run_cox <- function(score, score_name, role) {
  z <- as.numeric(scale(score))
  model_data <- data.frame(dfs_months = paired$dfs_months,
                           dfs_event = paired$dfs_event,
                           score_sd = z)
  fit <- coxph(Surv(dfs_months, dfs_event) ~ score_sd, data = model_data,
               ties = "efron", x = TRUE, y = TRUE)
  fit_summary <- summary(fit)
  beta <- unname(coef(fit)[[1]])
  standard_error <- fit_summary$coefficients[1, "se(coef)"]
  zph <- cox.zph(fit)
  dfbeta <- residuals(fit, type = "dfbeta")
  data.frame(
    score = score_name,
    role = role,
    n = nrow(model_data),
    events = sum(model_data$dfs_event),
    beta_per_SD = beta,
    hazard_ratio_per_SD = exp(beta),
    ci_low = exp(beta - qnorm(0.975) * standard_error),
    ci_high = exp(beta + qnorm(0.975) * standard_error),
    Wald_p_two_sided = fit_summary$coefficients[1, "Pr(>|z|)"],
    likelihood_ratio_p = unname(fit_summary$logtest[["pvalue"]]),
    concordance = unname(fit_summary$concordance[[1]]),
    PH_p = unname(zph$table[1, "p"]),
    max_absolute_dfbeta = max(abs(dfbeta)),
    stringsAsFactors = FALSE
  )
}

survival_rows <- lapply(seq_along(score_map), function(i) {
  run_cox(paired[[unname(score_map[[i]])]], names(score_map)[[i]],
          ifelse(i == 1L, "primary_exploratory", "secondary_exploratory"))
})
survival_rows[[length(survival_rows) + 1L]] <- run_cox(
  paired$grade_G3, "grade_G3_vs_G2", "clinical_comparator"
)
survival_models <- do.call(rbind, survival_rows)
survival_models$BH_q_within_secondary_family <- NA_real_
secondary <- survival_models$role == "secondary_exploratory"
survival_models$BH_q_within_secondary_family[secondary] <- p.adjust(
  survival_models$Wald_p_two_sided[secondary], method = "BH"
)
write.table(survival_models, file.path(out, "wave64_univariable_dfs_cox_models.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

# Published CHROME categorical score is retained only as a positive-control KM summary.
km_fit <- survfit(Surv(dfs_months, dfs_event) ~ CHROME_CATEGORICAL, data = paired)
km_times <- c(12, 36, 60, 120)
km <- summary(km_fit, times = km_times, extend = TRUE)
km_table <- data.frame(
  stratum = sub("CHROME_CATEGORICAL=", "", km$strata),
  time_months = km$time,
  n_risk = km$n.risk,
  n_event = km$n.event,
  survival = km$surv,
  standard_error = km$std.err,
  ci_low = km$lower,
  ci_high = km$upper,
  stringsAsFactors = FALSE
)
logrank <- survdiff(Surv(dfs_months, dfs_event) ~ CHROME_CATEGORICAL, data = paired, rho = 0)
logrank_p <- pchisq(logrank$chisq, df = length(logrank$n) - 1L, lower.tail = FALSE)
km_table$logrank_p <- logrank_p
write.table(km_table, file.path(out, "wave64_chrome_positive_control_km.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

paired_export <- paired[c(
  "join_id", "L_ID", "Patient_ID", "repository_sample_id", "sample_id", "grade_canonical",
  "IDH_Status_General", "CHROME_NUMERICAL", "CHROME_CATEGORICAL", "raw_probability_G3",
  "calibrated_probability_G3", "core12_score", "P7_top30_score", "Date_of_Surgery",
  "Date_Last_Followup", "Date_of_Recurrence", "Date_of_Metastasis", "Status",
  "dfs_analysis_date", "dfs_months", "dfs_event"
)]
write.table(paired_export, file.path(out, "wave64_paired_analysis_dataset.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE, na = "NA")

primary_cross <- cross[cross$score == "model30_probability", ]
primary_loo <- loo_summary[loo_summary$score == "model30_probability", ]
main_figure_gate <- primary_cross$spearman_rho > 0 &&
  primary_cross$permutation_p_two_sided < 0.05 &&
  primary_loo$direction_positive_all_omissions
status <- c(
  "{",
  '  "status": "PASS_COMPLETE",',
  '  "analysis_role": "paired_same_patient_cross_omic_not_independent_validation",',
  sprintf('  "n_paired": %d,', nrow(paired)),
  sprintf('  "n_dfs_events": %d,', sum(paired$dfs_event)),
  sprintf('  "primary_spearman_rho": %.12g,', primary_cross$spearman_rho),
  sprintf('  "primary_permutation_p": %.12g,', primary_cross$permutation_p_two_sided),
  sprintf('  "main_figure_gate": %s,', tolower(as.character(main_figure_gate))),
  '  "full_pipeline_bootstrap": "NOT_RUN",',
  sprintf('  "seed": %d', seed),
  "}"
)
writeLines(status, file.path(out, "wave64_status.json"))

cat(paste(status, collapse = "\n"), "\n")
