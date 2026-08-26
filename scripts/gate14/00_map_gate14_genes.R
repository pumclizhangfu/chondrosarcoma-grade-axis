#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

root <- normalizePath(getwd())
stopifnot(basename(root) == "chondrosarcoma_grade_ecosystem_project")

lock <- read.delim(file.path(root, "config", "gate14_exposure_gene_lock.tsv"),
                   stringsAsFactors = FALSE, check.names = FALSE)

mapped <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = lock$gene_symbol,
  keytype = "SYMBOL",
  columns = c("ENTREZID", "ENSEMBL", "CHR", "CHRLOC", "CHRLOCEND")
)

mapped <- mapped[!duplicated(mapped$SYMBOL), ]
mapped$chr <- mapped$CHR
mapped$gene_start_grch38 <- pmin(abs(mapped$CHRLOC), abs(mapped$CHRLOCEND), na.rm = TRUE)
mapped$gene_end_grch38 <- pmax(abs(mapped$CHRLOC), abs(mapped$CHRLOCEND), na.rm = TRUE)
mapped$strand <- ifelse(mapped$CHRLOC < 0 | mapped$CHRLOCEND < 0, "-", "+")
mapped <- mapped[, c("SYMBOL", "ENTREZID", "ENSEMBL", "chr",
                     "gene_start_grch38", "gene_end_grch38", "strand")]
names(mapped)[1:3] <- c("gene_symbol", "entrez_id", "ensembl_gene_id")

out <- merge(lock, mapped, by = "gene_symbol", all.x = TRUE, sort = FALSE)
out <- out[match(lock$gene_symbol, out$gene_symbol), ]
stopifnot(nrow(out) == nrow(lock), !anyNA(out$ensembl_gene_id),
          !anyNA(out$gene_start_grch38), !anyNA(out$gene_end_grch38))

out$window_start_grch38 <- pmax(1, out$gene_start_grch38 - 500000)
out$window_end_grch38 <- out$gene_end_grch38 + 500000

dir.create(file.path(root, "results", "gate14"), recursive = TRUE, showWarnings = FALSE)
write.table(out, file.path(root, "results", "gate14", "gate14_frozen_gene_annotation.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

message("Mapped ", nrow(out), " frozen Gate 14 genes to GRCh38 coordinates")
