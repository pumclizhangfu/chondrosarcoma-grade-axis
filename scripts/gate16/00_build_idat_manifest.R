#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(jsonlite))
root <- normalizePath(".", mustWork = TRUE)
sample_map <- read.delim(file.path(root, "results", "gate4", "emtab7264_four_modal_core_sample_map.tsv"),
                         check.names = FALSE)
g23 <- sample_map[sample_map$grade_binary %in% c("G2", "G3"), , drop = FALSE]
stopifnot(nrow(g23) == 56L)

rows <- do.call(rbind, lapply(seq_len(nrow(g23)), function(i) {
  files <- strsplit(g23$`E-MTAB-7263_data_file`[i], ";", fixed = TRUE)[[1]]
  files <- trimws(files)
  stopifnot(length(files) == 2L, all(grepl("_(Red|Grn)\\.idat$", files)))
  data.frame(sample_id = g23$sample_id[i], grade = g23$grade_binary[i], file_name = files)
}))
stopifnot(nrow(rows) == 112L, length(unique(rows$file_name)) == 112L)
base_url <- "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/263/E-MTAB-7263/Files"
rows$url <- paste0(base_url, "/", rows$file_name)
rows$destination <- file.path("data", "raw", "E-MTAB-7263_G2G3", rows$file_name)
api_file <- file.path(root, "data", "reference", "biostudies", "E-MTAB-7263_api.json")
stopifnot(file.exists(api_file))
api <- fromJSON(api_file, simplifyVector = FALSE)
collect_file_nodes <- function(x) {
  out <- list()
  if (is.list(x)) {
    if (!is.null(x$path) && !is.null(x$size) && identical(x$type, "file")) {
      out[[1]] <- data.frame(file_name = as.character(x$path), expected_bytes = as.numeric(x$size))
    } else {
      for (v in x) out <- c(out, collect_file_nodes(v))
    }
  }
  out
}
api_files <- do.call(rbind, collect_file_nodes(api))
api_files <- api_files[!duplicated(api_files$file_name), , drop = FALSE]
rows$expected_bytes <- api_files$expected_bytes[match(rows$file_name, api_files$file_name)]
stopifnot(!anyNA(rows$expected_bytes))
local_path <- file.path(root, rows$destination)
rows$observed_bytes <- ifelse(file.exists(local_path), file.info(local_path)$size, 0)
rows$download_status <- ifelse(rows$observed_bytes == rows$expected_bytes, "COMPLETE",
                               ifelse(rows$observed_bytes > 0, "PARTIAL", "MISSING"))
write.table(rows, file.path(root, "config", "gate16_idat_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pending <- rows[rows$download_status != "COMPLETE", , drop = FALSE]
cfg <- c(
  "parallel",
  "parallel-max = 8",
  "fail",
  "location",
  "continue-at = \"-\"",
  "retry = 3",
  "retry-all-errors",
  "retry-delay = 2",
  "connect-timeout = 30",
  "speed-limit = 1024",
  "speed-time = 30",
  "create-dirs",
  unlist(lapply(seq_len(nrow(pending)), function(i) {
    c(paste0("url = \"", pending$url[i], "\""),
      paste0("output = \"", pending$destination[i], "\""))
  }))
)
writeLines(cfg, file.path(root, "config", "gate16_curl_idat_resume.conf"))
cat("Frozen IDAT manifest:", nrow(rows), "files for", length(unique(rows$sample_id)), "G2/G3 samples;",
    sum(rows$download_status == "COMPLETE"), "complete;", nrow(pending), "pending\n")
