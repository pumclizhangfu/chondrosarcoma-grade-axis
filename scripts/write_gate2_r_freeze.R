#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(BiocManager)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args) >= 1) normalizePath(args[[1]]) else normalizePath(".")
output_path <- file.path(project_root, "environment", "gate2-r-freeze.txt")
installed <- installed.packages()
focus <- c(
  "R", "BiocManager", "rhdf5", "Matrix", "SingleCellExperiment",
  "scDblFinder", "SCEVAN", "BiocParallel", "ggplot2"
)
lines <- c(
  paste0("R=", getRversion()),
  paste0("Bioconductor=", BiocManager::version()),
  vapply(
    setdiff(focus, "R"),
    function(package) {
      version <- if (package %in% rownames(installed)) installed[package, "Version"] else "NOT_INSTALLED"
      paste0(package, "=", version)
    },
    character(1)
  ),
  "",
  "sessionInfo:",
  capture.output(sessionInfo())
)
writeLines(lines, output_path, useBytes = TRUE)
message("PASS: wrote ", output_path)
