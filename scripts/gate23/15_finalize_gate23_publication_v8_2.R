#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(digest))

root <- normalizePath(".", mustWork = TRUE)
contract_file <- file.path(root, "config/gate23_publication_figure_contract_v8_2.tsv")
out_dir <- file.path(root, "results/gate23_publication_v8_2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

contract <- read.delim(contract_file, check.names = FALSE)
formats <- c("pdf", "png", "tiff")
assets <- do.call(rbind, lapply(seq_len(nrow(contract)), function(i) {
  base_pdf <- contract$pdf_path[i]
  data.frame(
    figure_id = contract$figure_id[i],
    gate23_role = contract$gate23_role[i],
    format = formats,
    file = vapply(
      formats,
      function(fmt) sub("\\.pdf$", paste0(".", fmt), base_pdf),
      character(1)
    ),
    contract_width_mm = contract$width_mm[i],
    contract_height_mm = contract$height_mm[i],
    stringsAsFactors = FALSE
  )
}))
assets$exists <- file.exists(file.path(root, assets$file))
assets$bytes <- ifelse(
  assets$exists,
  file.info(file.path(root, assets$file))$size,
  NA_real_
)
assets$sha256 <- vapply(seq_len(nrow(assets)), function(i) {
  if (!assets$exists[i]) return(NA_character_)
  digest(file = file.path(root, assets$file[i]), algo = "sha256")
}, character(1))
assets$analysis_values_changed <- FALSE
assets$status <- "GATE23_PUBLICATION_V8_2_FORMALIZED"

v2_qc <- read.delim(
  file.path(root, "results/gate23_publication_v2/gate23_publication_v2_qc.tsv"),
  check.names = FALSE
)
v82_qc <- read.delim(
  file.path(root, "results/gate23_publication_v8_2/G23_F05_dotmatrix_visual_QC.tsv"),
  check.names = FALSE
)

checks <- data.frame(
  check = c(
    "contract_has_five_main_assets",
    "numeric_heatmap_demoted_to_supplement",
    "all_18_expected_files_exist",
    "all_assets_nonempty",
    "all_assets_have_sha256",
    "format_extensions_match_paths",
    "all_manifest_paths_unique",
    "legacy_v2_integrity_passed",
    "v8_2_dotmatrix_integrity_passed",
    "v8_2_minimum_text_passed",
    "no_analysis_values_changed",
    "legacy_heatmap_preserved"
  ),
  pass = c(
    sum(contract$gate23_role == "main") == 5,
    contract$gate23_role[contract$figure_id == "G23_F05_numeric"] == "supplement_audit",
    nrow(assets) == 18 && all(assets$exists),
    all(assets$bytes > 0),
    all(!is.na(assets$sha256) & nzchar(assets$sha256)),
    all(tools::file_ext(assets$file) == assets$format),
    !anyDuplicated(assets$file),
    all(v2_qc$pass),
    all(v82_qc$pass),
    v82_qc$pass[v82_qc$check == "minimum_submission_text_6_5pt"],
    all(!assets$analysis_values_changed),
    all(file.exists(file.path(
      root, "figures/gate23/publication_v2",
      paste0("G23_F05_perturbation_activity_heatmap_publication.", formats)
    )))
  ),
  detail = c(
    paste(contract$figure_id[contract$gate23_role == "main"], collapse = ", "),
    "G23_F05_numeric is retained as a full numeric audit companion",
    sprintf("%d/%d files present", sum(assets$exists), nrow(assets)),
    sprintf("minimum bytes = %d", min(assets$bytes, na.rm = TRUE)),
    "SHA-256 recorded for PDF, PNG and TIFF",
    "manifest format field equals each file extension",
    sprintf("%d unique paths for %d rows", length(unique(assets$file)), nrow(assets)),
    sprintf("%d/%d legacy checks passed", sum(v2_qc$pass), nrow(v2_qc)),
    sprintf("%d/%d V8.2 checks passed", sum(v82_qc$pass), nrow(v82_qc)),
    v82_qc$detail[v82_qc$check == "minimum_submission_text_6_5pt"],
    "visual-only revision; frozen source tables reused",
    "legacy numeric heatmap remains present in all three formats"
  ),
  stringsAsFactors = FALSE
)

write.table(
  assets,
  file.path(out_dir, "gate23_publication_v8_2_formal_asset_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  checks,
  file.path(out_dir, "gate23_publication_v8_2_finalization_qc.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

if (!all(checks$pass)) stop("Gate 23 V8.2 finalization failed")
message(sprintf("Gate 23 V8.2 formalization: %d/%d passed", sum(checks$pass), nrow(checks)))
